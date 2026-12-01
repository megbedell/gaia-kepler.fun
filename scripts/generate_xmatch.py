"""
Top-level driver for the gaia-kepler.fun cross-match pipeline.

This supersedes the older, clunkier `build_tables_w_dist.py` by running all four
HOWTO.md steps end to end for a given catalog (kepler / k2 / exoplanets):

    1. download the NASA target list         (nasa_tables.py)
    2. Gaia archive cone cross-match          (gaia_crossmatch.gaia_cone_crossmatch)
    3. Bailer-Jones distance cross-match       (bailerjones_crossmatch.bailerjones_crossmatch)
    4. combine + clean + write the final FITS subsets   (this module)

Steps 1-3 stay in their own modules/functions and are merely *called* from here;
step 4 (the combine/clean/angular-separation/subset-selection logic that used to
live in build_tables_w_dist.make_full_tables) moves into this module.

Each step reads/writes an intermediate file under `data/`, so a run can be
resumed or a single step re-run without repeating the expensive archive jobs
(--steps / --skip-existing below).

    python generate_xmatch.py --catalog exoplanets
    python generate_xmatch.py --catalog kepler --login
    python generate_xmatch.py --catalog kepler --steps combine   # reuse steps 1-3
"""

import argparse
import os

import numpy as np
import astropy.units as u
import astropy.coordinates as coord
from astropy.table import Table, join, unique
from pyia import GaiaData

from nasa_tables import (get_keplerstellar_table, get_kois_table,
                         get_k2targets_table, get_k2candidates_table,
                         get_confirmed_planets_table_current)
from gaia_crossmatch import gaia_cone_crossmatch, login_to_gaia
from bailerjones_crossmatch import bailerjones_crossmatch
from units import gaia_unit_map, kepler_unit_map


# ---------------------------------------------------------------------------
# Per-catalog configuration
# ---------------------------------------------------------------------------
# One entry per catalog. Everything that used to be scattered across the
# CATALOGS dict in gaia_crossmatch.py and the big if/elif in
# build_tables_w_dist.make_full_tables() is collected here so the step
# functions below stay catalog-agnostic.
#
# Fields:
#   id_col          join key / target id (kepid, epic_number, pl_name)
#   ra_col, dec_col NASA coordinate columns (also the ref-epoch coords for PM)
#   ang_dist_key    output name for the NASA<->Gaia angular separation column
#   mag_col         NASA magnitude compared to Gaia G in the best-match check
#   mag_diff_key    output name for (Gaia G - mag_col)
#   out_prefix      prefix for the final FITS products
#   coord_file      intermediate coord CSV (step 1 output / step 2 input)
#   gaia_file       intermediate Gaia cone-match FITS (step 2 output)
#   dist_file       intermediate Bailer-Jones FITS (step 3 output)
#   radii           list of arcsec radii to write subset FITS for
CATALOGS = {
    'kepler': dict(
        id_col='kepid', ra_col='ra_kic', dec_col='dec_kic',
        ang_dist_key='kepler_gaia_ang_dist',
        mag_col='kepmag', mag_diff_key='kepler_gaia_mag_diff',
        ref_epoch='J2000',  # KIC coordinates are 2MASS-epoch (~2000)
        match_radius=4.0,   # coarse KIC positions: bright/saturated & faint
                            # stars sit up to ~4" off; recoveries stay clean
                            # (see claude-validation radius sweep)
        out_prefix='kepler_dr3_',
        coord_file='kic_lc_coords.csv',
        gaia_file='kepler-dr3-30arcsec.fits',
        dist_file='kepler_30arcsec_dist.fits',
        gaia_chunk_size=50000,  # batch the ~200k-target upload for robustness
        radii=(20., 4.),
    ),
    'k2': dict(
        id_col='epic_number', ra_col='ra_epic', dec_col='dec_epic',
        ang_dist_key='k2_gaia_ang_dist',
        mag_col='k2_kepmag', mag_diff_key='k2_gaia_mag_diff',
        ref_epoch='J2000',  # EPIC coordinates are 2MASS-epoch (~2000)
        match_radius=4.0,   # coarse EPIC positions, as for Kepler
        out_prefix='k2_dr3_',
        coord_file='epic_coords.csv',
        gaia_file='k2-dr3-30arcsec.fits',
        dist_file='k2_30arcsec_dist.fits',
        gaia_chunk_size=25000,  # ~392k targets: a single upload/download drops
                                # the connection (SSL/IncompleteRead), so batch
                                # (each batch is retried on transient failures)
        radii=(20., 4.),
    ),
    'exoplanets': dict(
        # V (sy_vmag), not the NASA-listed Gaia G, is differenced against our
        # own Gaia G: an independent band makes the brightness check a real
        # cross-check rather than G-vs-G (which is near-circular, and the NASA
        # Gaia G may even be the DR2 value for the wrong source).
        id_col='pl_name', ra_col='ra_nasa', dec_col='dec_nasa',
        ang_dist_key='nasa_gaia_ang_dist',
        mag_col='sy_vmag', mag_diff_key='nasa_gaia_mag_diff',
        # NExScI pscomppars positions are NOT at J2000: ra_reflink is dominated
        # by TICv8 (Gaia-DR2 based), and for clean high-PM matches the raw
        # DR3-epoch separation is exactly |PM| x 0.50 yr -- i.e. the coordinates
        # sit at the Gaia DR2 epoch, J2015.5. Using J2000 here spuriously shifts
        # high-PM hosts by ~PM x 16 yr and corrupts their matches.
        ref_epoch='J2015.5',
        match_radius=1.0,   # Gaia-precise NExScI positions: host sits at ~0",
                            # so a wider window only admits distant neighbours
        out_prefix='exoplanets_dr3_',
        coord_file='confirmed_coords.csv',
        gaia_file='exoplanets-dr3-30arcsec.fits',
        dist_file='exoplanets_30arcsec_dist.fits',
        radii=(4.,),   # no 20 arcsec product for confirmed planets
    ),
}

# --- Gaia identifier naming convention ---------------------------------------
# Several "Gaia IDs" meet in the final table and MUST stay distinguishable:
#   source_id          the Gaia DR3 source_id WE matched, from
#                      gaiadr3.gaia_source_lite in step 2 -- the authoritative,
#                      this-pipeline cross-match. Left as `source_id` (the
#                      standard Gaia column / our join key).
#   gaia_dr3_id_nasa   the Gaia DR3 id the NASA Exoplanet Archive lists for the
#   gaia_dr2_id_nasa   host, and its DR2 id (pscomppars `gaia_dr3_id` /
#                      `gaia_dr2_id`). NOT guaranteed to agree with our match.
# Both NASA columns are renamed with a `_nasa` suffix on load so NASA's listed
# ids can never be mistaken for the DR3 id we matched ourselves. Keeping them all
# lets downstream users see where our DR3 match and NASA's listed source differ
# (and compare our DR3 id directly against NASA's gaia_dr3_id_nasa).
NASA_GAIA_ID_COLS = ('gaia_dr2_id', 'gaia_dr3_id')  # as delivered by pscomppars
NASA_GAIA_ID_SUFFIX = '_nasa'  # renamed to gaia_dr2_id_nasa / gaia_dr3_id_nasa

# Contamination geometry. Kepler's pixels are ~3.98"/px, and photometric
# apertures are a few pixels across, so flux from neighbours out to several
# arcsec bleeds into a target's aperture. `CONTAM_RADIUS_ARCSEC` is the aperture
# radius over which neighbour flux is summed for the contamination estimate.
CONTAM_RADIUS_ARCSEC = 4.0

# Best-match ("1to1") vetting thresholds. The match radius is per-catalog
# (CATALOGS[...]['match_radius']): 4" for Kepler/K2 (coarse KIC/EPIC positions
# scatter true counterparts out to ~4", recoveries verified clean) and 1" for
# the Gaia-precise NExScI exoplanet positions. GOOD_MAX_SEP_ARCSEC is only the
# fallback default if a catalog omits match_radius.
GOOD_MAX_SEP_ARCSEC = 1.0
GOOD_MAX_MAG_DIFF = 2.0

# PM correction is applied to sources with net proper motion at/above this
# (arcsec/yr); below it the epoch shift is negligible.
PM_THRESHOLD_ARCSEC_YR = 0.001

STEPS = ('nasa', 'gaia', 'bailerjones', 'combine')


# ---------------------------------------------------------------------------
# Step 1 -- NASA target list (thin wrappers over nasa_tables.py)
# ---------------------------------------------------------------------------
def get_nasa_table(catalog, data_dir='../data/', cache=True):
    """
    Return the full NASA parameter table for `catalog` (the table joined into
    the final product in step 4), dispatching to the right nasa_tables loader.
    The RA/Dec columns are renamed to the catalog's ra_col/dec_col so the same
    table also feeds the step-2 coordinate upload (one download, not two).

    kepler  -> Kepler stellar (q1_q17_dr25_stellar)  + planet? status column
    k2      -> K2 targets (+ candidate disposition join)
    exoplanets -> confirmed planets (pscomppars, cached to data/)

    For exoplanets, NASA's own Gaia identifiers (`NASA_GAIA_ID_COLS`) each get a
    `NASA_GAIA_ID_SUFFIX` here (-> gaia_dr2_id_nasa / gaia_dr3_id_nasa) so they
    never collide with the Gaia DR3 `source_id` we match ourselves in step 2.

    TODO: the Kepler stellar and K2 target loaders still hit the legacy nstedAPI
    endpoints, which (like the retired `exoplanets` table) may need a TAP port;
    a local `<catalog>_table.csv` cache under data_dir is read if present.
    """
    cfg = CATALOGS[catalog]

    if catalog == 'kepler':
        cache_path = os.path.join(data_dir, 'kepler_table.csv')
        if os.path.exists(cache_path):
            tbl = Table.read(cache_path)
        else:
            select = ('kepid,tm_designation,kepmag,ra,dec'
                      ',teff,teff_err1,teff_err2,teff_prov'
                      ',logg,logg_err1,logg_err2,logg_prov'
                      ',feh,feh_err1,feh_err2,feh_prov'
                      ',radius,radius_err1,radius_err2'
                      ',mass,mass_err1,mass_err2,prov_sec'
                      ',nconfp,nkoi,ntce,jmag,hmag,kmag')
            tbl = get_keplerstellar_table(select=select, cache=cache)
            tbl.write(cache_path, overwrite=True)
        # planet-host status column derived from the KOI / confirmed counts
        tbl['planet?'] = 'none'
        tbl['planet?'][tbl['nkoi'] > 0] = 'cand'
        tbl['planet?'][tbl['nconfp'] > 0] = 'conf'
        # attach the KOI disposition per star from the DR25 KOI table (parallel
        # to the K2 k2c_disp column). A star can host several KOIs with mixed
        # dispositions, so collapse to the best one (CONFIRMED > CANDIDATE >
        # FALSE POSITIVE) rather than an arbitrary first.
        koi = get_kois_table(select='kepid,koi_disposition')
        rank = {'CONFIRMED': 0, 'CANDIDATE': 1, 'FALSE POSITIVE': 2}
        koi['_rank'] = [rank.get(str(d).upper().strip(), 3)
                        for d in koi['koi_disposition']]
        koi.sort(['kepid', '_rank'])
        koi = unique(koi, keys='kepid', keep='first')
        to_join = koi['kepid', 'koi_disposition']
        to_join.rename_column('koi_disposition', 'koi_disp')
        tbl = join(tbl, to_join, keys='kepid', join_type='left')

    elif catalog == 'k2':
        select = ('epic_number,tm_name,k2_campaign_str,k2_type,k2_lcflag'
                  ',k2_scflag,ra,dec'
                  ',k2_teff,k2_tefferr1,k2_tefferr2,k2_logg,k2_loggerr1'
                  ',k2_loggerr2,k2_metfe,k2_metfeerr1,k2_metfeerr2,k2_rad'
                  ',k2_raderr1,k2_raderr2,k2_mass,k2_masserr1,k2_masserr2'
                  ',k2_kepmag,k2_kepmagerr,k2_kepmagflag')
        tbl = get_k2targets_table(select=select, cache=cache)
        # attach the candidate disposition, one row per host EPIC. k2pandc has one
        # row per parameter set (default_flag == 1 is the adopted one) and the
        # host EPIC as the string epic_hostname ("EPIC 211390903"); k2c_disp keeps
        # the historical output name. (The old k2c_note has no k2pandc analogue.)
        cand = get_k2candidates_table()
        cand = cand[np.asarray(cand['default_flag']) == 1]
        # parse the host EPIC number, dropping masked/malformed epic_hostname
        # ('--') that don't match "EPIC <number>"
        def _epic_num(h):
            parts = str(h).split(' ')
            if len(parts) < 2:
                return -1
            digits = parts[1].split('.')[0]
            return int(digits) if digits.isdigit() else -1
        epn = np.array([_epic_num(h) for h in cand['epic_hostname']])
        cand = cand[epn > 0]
        cand['epic_number'] = epn[epn > 0]
        cand = unique(cand, keys='epic_number', keep='first')
        to_join = cand['epic_number', 'disposition']
        to_join.rename_column('disposition', 'k2c_disp')
        tbl = join(tbl, to_join, keys='epic_number', join_type='left')

    elif catalog == 'exoplanets':
        cache_path = os.path.join(data_dir, 'confirmed_planets_table.csv')
        tbl = get_confirmed_planets_table_current(cache_path=cache_path)
        # tag NASA's own Gaia ids so they can't be mistaken for our matched one
        for c in NASA_GAIA_ID_COLS:
            if c in tbl.colnames:
                tbl.rename_column(c, c + NASA_GAIA_ID_SUFFIX)
        # strip stray whitespace on the join key (matches clean_gaia_table)
        tbl['pl_name'] = [p.strip() for p in tbl['pl_name']]

    else:
        raise ValueError('unknown catalog {0!r}'.format(catalog))

    # Bring the NASA coordinates onto the pipeline convention (ra_kic/ra_epic/
    # ra_nasa). The exoplanets loader already returns ra_nasa/dec_nasa.
    for src, dst in (('ra', cfg['ra_col']), ('dec', cfg['dec_col'])):
        if src in tbl.colnames and dst not in tbl.colnames:
            tbl.rename_column(src, dst)

    return clean_nasa_table(tbl)


def write_coord_file(catalog, nasa_table, data_dir='../data/'):
    """
    Derive the (id, ra, dec) coordinate CSV that step 2 uploads to the Gaia
    archive, straight from the NASA table returned by get_nasa_table() -- no
    second download. Rows with a non-finite coordinate are dropped so the
    archive upload does not choke. Returns the CSV path.
    """
    cfg = CATALOGS[catalog]
    keep = [cfg['id_col'], cfg['ra_col'], cfg['dec_col']]
    coords = Table(nasa_table[keep], copy=True)
    ra = np.asarray(coords[cfg['ra_col']], dtype=float)
    dec = np.asarray(coords[cfg['dec_col']], dtype=float)
    coords = coords[np.isfinite(ra) & np.isfinite(dec)]
    path = os.path.join(data_dir, cfg['coord_file'])
    coords.write(path, format='ascii.csv', overwrite=True)
    print('wrote {0} target coordinates to {1}'.format(len(coords), path))
    return path


# ---------------------------------------------------------------------------
# Step 2 -- Gaia cone cross-match (calls gaia_crossmatch.py)
# ---------------------------------------------------------------------------
def run_gaia_step(catalog, cfg, data_dir='../data/', radius_arcsec=30.,
                  login=False, chunk_size=None, **login_kwargs):
    """
    Cone cross-match the coord list against Gaia DR3 by calling
    gaia_cone_crossmatch(), writing cfg['gaia_file'] under data_dir.
    `chunk_size` (or cfg['gaia_chunk_size']) batches the upload for large lists.
    Returns the matched table.
    """
    coord_path = os.path.join(data_dir, cfg['coord_file'])
    out_file = os.path.join(data_dir, cfg['gaia_file'])
    if chunk_size is None:
        chunk_size = cfg.get('gaia_chunk_size')
    return gaia_cone_crossmatch(coord_path, cfg['ra_col'], cfg['dec_col'],
                                id_col=cfg['id_col'], out_file=out_file,
                                radius_arcsec=radius_arcsec, login=login,
                                chunk_size=chunk_size, **login_kwargs)


# ---------------------------------------------------------------------------
# Step 3 -- Bailer-Jones distances (calls bailerjones_crossmatch.py)
# ---------------------------------------------------------------------------
def run_bailerjones_step(catalog, cfg, data_dir='../data/',
                         login=False, **login_kwargs):
    """
    Join the Gaia source_ids from step 2 to the Bailer-Jones (2021) distances by
    calling bailerjones_crossmatch(), writing cfg['dist_file'] under data_dir.
    Returns the distance table.
    """
    gaia_path = os.path.join(data_dir, cfg['gaia_file'])
    out_file = os.path.join(data_dir, cfg['dist_file'])
    return bailerjones_crossmatch(gaia_path, out_file=out_file, login=login,
                                  **login_kwargs)


# ---------------------------------------------------------------------------
# Step 4 -- combine + clean + subsets (moved out of build_tables_w_dist.py)
# ---------------------------------------------------------------------------
def clean_gaia_table(tbl, cfg):
    """
    Add Gaia units, drop the cross-match _oid column (if the by-hand match left
    one), normalise the radial velocity / angdist columns, and seed
    ang_dist_key + pm_corrected. (Port of build_tables_w_dist.clean_gaia_table,
    made catalog-agnostic via cfg.)
    """
    # legacy by-hand cross-matches carried a <catalog>_oid column; the automated
    # gaia_cone_crossmatch does not, so remove it only if present
    oid_cols = [c for c in tbl.colnames if c.endswith('_oid')]
    if oid_cols:
        tbl.remove_columns(oid_cols)
    # DR3 gaia_source_lite already exposes radial_velocity; older tables used
    # dr2_radial_velocity
    if ('radial_velocity' not in tbl.colnames
            and 'dr2_radial_velocity' in tbl.colnames):
        tbl.rename_column('dr2_radial_velocity', 'radial_velocity')
        if 'dr2_radial_velocity_error' in tbl.colnames:
            tbl.rename_column('dr2_radial_velocity_error',
                              'radial_velocity_error')
    if cfg['id_col'] == 'pl_name':  # strip stray whitespace on the join key
        tbl['pl_name'] = [p.strip() for p in tbl['pl_name']]

    for col in tbl.colnames:
        if col in gaia_unit_map:
            if not isinstance(gaia_unit_map[col], u.UnrecognizedUnit):
                tbl[col].unit = gaia_unit_map[col]

    tbl['angdist'] = tbl['angdist'].to(u.arcsec)
    tbl[cfg['ang_dist_key']] = np.array(tbl['angdist']) * u.arcsec
    tbl['pm_corrected'] = False
    if hasattr(tbl['radial_velocity'], 'fill_value'):
        tbl['radial_velocity'].fill_value = 0.0  # avoid ERFA blow-up on join
    return tbl


def clean_dist_table(tbl):
    """
    Dedupe the Bailer-Jones table to one row per source_id and attach parsec
    units. Handles the (E)DR3 external.gaiaedr3_distance schema written by
    bailerjones_crossmatch.py (r_med_geo / r_lo_geo / r_hi_geo + *_photogeo +
    string `flag`), and falls back to the legacy DR2 ARI-Gaia schema.
    """
    tbl = unique(tbl, keys='source_id')
    if 'r_med_geo' in tbl.colnames:  # (E)DR3 Bailer-Jones (2021)
        for col in ['r_med_geo', 'r_lo_geo', 'r_hi_geo',
                    'r_med_photogeo', 'r_lo_photogeo', 'r_hi_photogeo']:
            if col in tbl.colnames:
                tbl[col].unit = u.parsec
        if 'flag' in tbl.colnames:  # avoid a generic name colliding on join
            tbl.rename_column('flag', 'r_flag')
    else:  # legacy DR2 ARI-Gaia geometric_distance
        tbl.rename_column('r_len', 'r_length_prior')
        tbl.rename_column('result_flag', 'r_result_flag')
        tbl.rename_column('modality_flag', 'r_modality_flag')
        for col in ['r_est', 'r_lo', 'r_hi', 'r_length_prior']:
            tbl[col].unit = u.parsec
    return tbl


def clean_nasa_table(tbl):
    """Attach kepler_unit_map units. (Port of clean_kepler_table.)"""
    for col in tbl.colnames:
        if col in kepler_unit_map:
            if not isinstance(kepler_unit_map[col], u.UnrecognizedUnit):
                tbl[col].unit = kepler_unit_map[col]
    return tbl


def compute_angular_separations(table, cfg):
    """
    Compute the NASA<->Gaia angular separation, propagating Gaia proper motions
    from the Gaia ref epoch to the NASA coordinate epoch (cfg['ref_epoch'];
    J2000 for KIC/EPIC, J2015.5 for the Gaia-DR2-based NExScI positions) for
    sources with net PM >= PM_THRESHOLD_ARCSEC_YR, and set the pm_corrected flag.
    Sorts within each target by separation. (Port of the pyia/apply_space_motion
    block.)
    """
    ra_key, dec_key, ang_dist_key = cfg['ra_col'], cfg['dec_col'], cfg['ang_dist_key']

    # Build the coordinate frame from the *joined* table so row order matches the
    # fast_mask below (an inner join can have dropped rows).
    table.sort('source_id')
    coordtable = GaiaData(table)
    # pyia >=1.4: fill_value is a distance, and negative parallaxes need
    # allow_negative=True before filling.
    parallax_fill_dist = (1e-5 * u.mas).to(u.pc, equivalencies=u.parallax())
    gaiaCoord = coordtable.get_skycoord(
        distance=coordtable.get_distance(min_parallax=1e-3 * u.mas,
                                         fill_value=parallax_fill_dist,
                                         allow_negative=True),
        radial_velocity=coordtable.get_radial_velocity(fill_value=0. * u.km / u.s))

    fast_mask = np.sqrt(table['pmra'].to(u.arcsec / u.yr).value**2
                        + table['pmdec'].to(u.arcsec / u.yr).value**2) \
        >= PM_THRESHOLD_ARCSEC_YR
    gaiaCoord_fast = gaiaCoord[fast_mask]
    refCoord_fast = coord.SkyCoord(ra=table[ra_key][fast_mask],
                                   dec=table[dec_key][fast_mask],
                                   obstime=cfg['ref_epoch'])  # NASA coord epoch
    gaiaCoord_fast_shifted = gaiaCoord_fast.apply_space_motion(
        new_obstime=refCoord_fast.obstime)
    sep = refCoord_fast.separation(gaiaCoord_fast_shifted)
    assert np.all(sep <= 10. * u.deg)  # bug check

    table[ang_dist_key][fast_mask] = sep.arcsec
    table['pm_corrected'][fast_mask] = True
    table.sort([cfg['id_col'], ang_dist_key])  # nearest first, within each target
    return table


def compute_contamination(table, cfg, primary_ids,
                          radius_arcsec=CONTAM_RADIUS_ARCSEC, weight_fn=None):
    """
    Estimate, for each target, the fraction of aperture flux contributed by
    Gaia sources *other* than the adopted primary -- i.e. the blend fraction:

        contamination = 1 - (w_primary * f_primary) / sum_j (w_j * f_j)

    over neighbours j within `radius_arcsec`, where f_j is a relative Gaia flux
    (10**(-0.4 * phot_g_mean_mag); gaia_source_lite carries no raw flux, and the
    zeropoint cancels in the ratio) and w_j = weight_fn(sep_arcsec) is the
    fraction of source j's flux expected to land in the target's aperture. The
    default weight is a top-hat (w=1 inside the aperture, computed by the radius
    cut itself), so contamination reduces to 1 - f_primary / (total neighbour
    flux). A Gaussian/Kepler-PRF weight can be supplied via weight_fn without
    touching callers.

    Worked from the untrimmed cone table so no in-aperture neighbour is missed.
    Returns {target id: contamination in [0, 1]}; NaN where the aperture holds no
    valid flux. Neighbours with no G magnitude contribute 0.
    """
    ids = np.asarray(table[cfg['id_col']])
    sep = np.asarray(table[cfg['ang_dist_key']].to(u.arcsec).value)
    # gaiadr3.gaia_source_lite has no raw phot_g_mean_flux, so use a relative
    # flux from the G magnitude (10**(-0.4 G)); the zeropoint cancels in the
    # ratio. Sources with no G magnitude contribute nothing.
    gmag = np.ma.filled(np.ma.masked_invalid(
        np.ma.getdata(table['phot_g_mean_mag']).astype(float)), np.nan)
    flux = np.where(np.isfinite(gmag), 10.0 ** (-0.4 * gmag), 0.0)
    sid = np.asarray(table['source_id'])

    within = sep <= radius_arcsec
    ids, sep, flux, sid = ids[within], sep[within], flux[within], sid[within]
    weight = np.ones_like(flux) if weight_fn is None else np.asarray(weight_fn(sep))
    wflux = weight * flux

    uids, inv = np.unique(ids, return_inverse=True)
    total = np.zeros(len(uids))
    np.add.at(total, inv, wflux)

    # per-row: is this the adopted primary for its target?
    prim_sid = np.array([primary_ids.get(t, None) for t in uids])
    is_primary = sid == prim_sid[inv]
    ptot = np.zeros(len(uids))
    np.add.at(ptot, inv, wflux * is_primary)

    with np.errstate(divide='ignore', invalid='ignore'):
        contam = np.where(total > 0, 1.0 - ptot / total, np.nan)
    return dict(zip(uids, contam))


def select_best_matches(table, cfg, contamination=None):
    """
    Build the vetted one-to-one 'best match' catalog for ANY catalog: adopt, per
    target, the NEAREST Gaia source that is both within the catalog's match
    radius (cfg['match_radius'], default GOOD_MAX_SEP_ARCSEC) and photometrically
    consistent (|Gaia G - cfg['mag_col']| <= GOOD_MAX_MAG_DIFF). Keyed on
    cfg['id_col'].

    Adopting the nearest *colour-consistent* source (rather than simply the
    nearest) gives the desired fallback: if the closest source is a faint
    interloper whose colour is off, the next-nearest source within the radius is
    considered, and adopted if its colour is suitable, instead of dropping the
    target outright. A blend where a comparably close neighbour also sits in the
    aperture is kept (the adopted host is still the nearest sane source) and
    flagged instead by the 'contamination' column rather than excluded here.

    If `contamination` (from compute_contamination) is given, attach it as a
    'contamination' column. Returns the vetted best-match table (the '1to1' FITS).
    """
    id_col, ang_dist_key = cfg['id_col'], cfg['ang_dist_key']
    mag_col, mag_diff_key = cfg['mag_col'], cfg['mag_diff_key']

    table[mag_diff_key] = table['phot_g_mean_mag'] - table[mag_col]

    # candidates: within the match radius AND colour-consistent with the host
    radius = cfg.get('match_radius', GOOD_MAX_SEP_ARCSEC)
    md = np.abs(np.asarray(table[mag_diff_key], dtype=float))
    within = np.asarray(table[ang_dist_key].to(u.arcsec).value) <= radius
    colour_ok = np.isfinite(md) & (md <= GOOD_MAX_MAG_DIFF)
    cand = table[within & colour_ok]

    # adopt the nearest surviving candidate per target
    cand.sort([id_col, ang_dist_key])
    good = unique(cand, keys=id_col, keep='first')

    if contamination is not None:
        good['contamination'] = [contamination.get(t, np.nan)
                                 for t in np.asarray(good[id_col])]
    good.sort([id_col, ang_dist_key])
    return good


def combine_and_write(catalog, cfg, gaia_tbl, dist_tbl, nasa_tbl,
                      data_dir='../data/'):
    """
    Join Gaia + Bailer-Jones + NASA, compute PM-corrected separations, then for
    EVERY catalog: pick the best match (select_best_matches), estimate the
    aperture contamination (compute_contamination), and write the vetted
    best-match FITS (cfg['out_prefix'] + '1to1.fits') alongside the radius-cut
    subsets (cfg['radii']). Returns the full combined table.
    """
    id_col, ang_dist_key = cfg['id_col'], cfg['ang_dist_key']

    gaia_tbl = clean_gaia_table(gaia_tbl, cfg)
    # the Gaia table already carries ra_col/dec_col from the upload, so drop the
    # NASA copies to avoid a join collision (keep everything else from NASA)
    nasa_tbl = nasa_tbl.copy()
    nasa_tbl.remove_columns([c for c in (cfg['ra_col'], cfg['dec_col'])
                             if c in nasa_tbl.colnames])

    if dist_tbl is not None:
        dist_tbl = clean_dist_table(dist_tbl)
        gaia_tbl = join(gaia_tbl, dist_tbl, keys='source_id', join_type='left')
    table = join(gaia_tbl, nasa_tbl, keys=id_col)

    table = compute_angular_separations(table, cfg)

    def out_path(name):
        return os.path.join(data_dir, cfg['out_prefix'] + name)

    for r in cfg['radii']:
        sub = table[table[ang_dist_key] <= r * u.arcsec]
        path = out_path('{0:g}arcsec.fits'.format(r))
        sub.write(path, format='fits', overwrite=True)
        print('{0} stars with matches within {1:g} arcsec -> {2}'.format(
            len(np.unique(sub[id_col])), r, path))

    # adopt the best match first, then key contamination to that adopted host
    # (which may not be the raw nearest source if the nearest failed the colour
    # cut and a next-nearest source was taken instead).
    one2one = select_best_matches(table, cfg)
    primary_ids = dict(zip(np.asarray(one2one[id_col]),
                           np.asarray(one2one['source_id'])))
    contamination = compute_contamination(table, cfg, primary_ids)
    one2one['contamination'] = [contamination.get(t, np.nan)
                                for t in np.asarray(one2one[id_col])]

    one2one_path = out_path('1to1.fits')
    one2one.write(one2one_path, format='fits', overwrite=True)
    print('{0} stars with vetted one-to-one matches -> {1}'.format(
        len(np.unique(one2one[id_col])), one2one_path))

    return table


# ---------------------------------------------------------------------------
# Orchestration
# ---------------------------------------------------------------------------
def generate_xmatch(catalog, steps=STEPS, data_dir='../data/',
                    radius_arcsec=30., login=False, skip_existing=False,
                    chunk_size=None, **login_kwargs):
    """
    Run the requested `steps` for one catalog, end to end.

    Intermediate products (coord CSV, Gaia FITS, distance FITS) are written
    under data_dir so any step can be re-run in isolation; `skip_existing`
    reuses an intermediate that is already on disk instead of recomputing it.
    """
    cfg = CATALOGS[catalog]
    coord_path = os.path.join(data_dir, cfg['coord_file'])
    gaia_path = os.path.join(data_dir, cfg['gaia_file'])
    dist_path = os.path.join(data_dir, cfg['dist_file'])

    # log in once up front; the Gaia session then persists across steps
    if login and ({'gaia', 'bailerjones'} & set(steps)):
        login_to_gaia(user=login_kwargs.get('user'),
                      password=login_kwargs.get('password'),
                      credentials_file=login_kwargs.get('credentials_file'))

    # Step 1 -- NASA table (also needed by the combine step for the final join)
    nasa_tbl = None
    if {'nasa', 'combine'} & set(steps):
        nasa_tbl = get_nasa_table(catalog, data_dir=data_dir)
    if 'nasa' in steps:
        if skip_existing and os.path.exists(coord_path):
            print('reusing existing {0}'.format(coord_path))
        else:
            write_coord_file(catalog, nasa_tbl, data_dir=data_dir)

    # Step 2 -- Gaia cone cross-match (already logged in above, so login=False)
    if 'gaia' in steps:
        if skip_existing and os.path.exists(gaia_path):
            print('reusing existing {0}'.format(gaia_path))
        else:
            run_gaia_step(catalog, cfg, data_dir=data_dir,
                          radius_arcsec=radius_arcsec, login=False,
                          chunk_size=chunk_size)

    # Step 3 -- Bailer-Jones distances
    if 'bailerjones' in steps:
        if skip_existing and os.path.exists(dist_path):
            print('reusing existing {0}'.format(dist_path))
        else:
            run_bailerjones_step(catalog, cfg, data_dir=data_dir, login=False)

    # Step 4 -- combine + write
    if 'combine' in steps:
        gaia_tbl = Table.read(gaia_path)
        dist_tbl = Table.read(dist_path) if os.path.exists(dist_path) else None
        if dist_tbl is None:
            print('note: {0} not found; combining without Bailer-Jones '
                  'distances'.format(dist_path))
        combine_and_write(catalog, cfg, gaia_tbl, dist_tbl, nasa_tbl,
                          data_dir=data_dir)


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--catalog', required=True, choices=sorted(CATALOGS))
    ap.add_argument('--steps', nargs='+', choices=STEPS, default=list(STEPS),
                    help='subset of steps to run (default: all)')
    ap.add_argument('--data-dir', default='../data/')
    ap.add_argument('--radius', type=float, default=30.,
                    help='Gaia cone radius in arcsec (default 30)')
    ap.add_argument('--skip-existing', action='store_true',
                    help='reuse intermediate files already on disk')
    ap.add_argument('--login', action='store_true',
                    help='log in to the Gaia archive (recommended for kepler/k2)')
    ap.add_argument('--chunk-size', type=int, default=None,
                    help='batch the Gaia upload into groups of this many targets '
                         '(overrides the per-catalog default; use for very large '
                         'lists that drop the connection in one shot)')
    ap.add_argument('--user')
    ap.add_argument('--credentials-file')
    args = ap.parse_args()

    generate_xmatch(args.catalog, steps=args.steps, data_dir=args.data_dir,
                    radius_arcsec=args.radius, login=args.login,
                    skip_existing=args.skip_existing, chunk_size=args.chunk_size,
                    user=args.user, credentials_file=args.credentials_file)


if __name__ == '__main__':
    main()
