"""
Cross-match the Kepler, K2 and confirmed-exoplanet target lists with Gaia DR4.

The pipeline runs in steps, each of which writes an intermediate file under
``--data-dir`` so that any step can be re-run on its own:

``targets``
    Download the target list from the NASA Exoplanet Archive. Kepler and K2
    targets are labelled with ``planet_status`` (confirmed / candidate /
    falsepositive / none) from the Kepler stellar and KOI tables and the K2
    planets-and-candidates table.
``gaia``
    Cone search ``gaia_source`` around every target.
``allsource``
    Cone search the ``all_source`` tables, which also hold faint and
    low-quality sources, for the contamination estimate.
``ancillary``
    Look up which other DR4 data products exist for each matched source.
``validation``
    Look up DR4's own DR3 and 2MASS counterparts of the matched sources,
    for the debug table.
``combine``
    Compute separations, select one-to-one matches and write the products.

Products (under ``--data-dir``):

* ``<catalog>_dr4_<r>arcsec.fits``: every target / Gaia source pair within
  ``r`` arcsec (20, 4 and 1 arcsec for Kepler and K2; 1 arcsec for exoplanets).
* ``<catalog>_dr4_1to1.fits``: one vetted Gaia DR4 source per target.
* ``<catalog>_dr4_debug.fits``: validation checks of the 1to1 matches; not
  meant for users of the cross-match.

Usage::

    python dr4_match.py --catalog kepler --login
    python dr4_match.py --catalog exoplanets --steps combine
    python dr4_match.py --catalog k2 --dry-run    # print the ADQL and exit

Table and column names follow the draft Gaia DR4 data model (June 2026).
"""

import argparse
import os
import warnings

import numpy as np
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table, join

from nasa_tables import (get_keplerstellar_table, get_k2targets_table,
                         get_confirmed_planets_table_current, get_tap_table,
                         get_k2candidates_table)

__all__ = ['CATALOGS', 'load_targets', 'cone_query', 'ancillary_queries',
           'validation_queries', 'match_separations', 'select_one_to_one',
           'contamination', 'summarize_ancillary', 'compare_ids', 'make_debug',
           'planet_status',
           'make_products']

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

#: Per-catalog settings.
#:
#: ``host_col`` identifies the physical star (one exoplanet host has one row
#: per planet). ``tmass_col`` is the catalog's own 2MASS designation, used
#: only in the debug table. ``epoch`` is the epoch of the catalog coordinates in Julian
#: years: KIC/EPIC positions are 2MASS-based (~J2000) and NExScI positions are
#: Gaia DR2-based (J2015.5). ``cone_radius`` exceeds the largest product radius
#: so that high proper-motion sources survive the epoch correction.
CATALOGS = {
    'kepler': dict(
        id_col='kepid', host_col='kepid', other_id_cols=['tm_designation'],
        tmass_col='tm_designation',
        ra_col='ra_kic', dec_col='dec_kic', mag_col='kepmag',
        epoch=2000.0, cone_radius=30.0, match_radius=4.0,
        radii=[20.0, 4.0, 1.0]),
    'k2': dict(
        id_col='epic_number', host_col='epic_number', other_id_cols=['tm_name'],
        tmass_col='tm_name',
        ra_col='ra_epic', dec_col='dec_epic', mag_col='k2_kepmag',
        epoch=2000.0, cone_radius=30.0, match_radius=4.0,
        radii=[20.0, 4.0, 1.0]),
    'exoplanets': dict(
        id_col='pl_name', host_col='hostname', tmass_col=None,
        other_id_cols=['hostname', 'tic_id', 'gaia_dr3_id_nasa',
                       'gaia_dr2_id_nasa'],
        ra_col='ra_nasa', dec_col='dec_nasa', mag_col='sy_vmag',
        epoch=2015.5, cone_radius=10.0, match_radius=1.0,
        radii=[1.0]),
}

CONTAM_RADIUS = 4.0       # arcsec; ~1 Kepler pixel
ALLSOURCE_RADIUS = 10.0   # arcsec; CONTAM_RADIUS plus room for proper motion
MAX_MAG_DIFF = 2.0        # mag; |G - catalog mag| allowed in the 1to1 match
CONTAM_DISCREPANT = 0.1   # flag |contamination - contamination_gs| above this

#: all_source_astrometry.quality_flag bits that mark a source to ignore when
#: summing neighbour flux: bit 3 (lost a duplication) and bit 4 (spurious).
BAD_QUALITY_BITS = 0b11000

GAIA_COLUMNS = ['source_id', 'ra', 'dec', 'ref_epoch', 'pmra', 'pmdec',
                'parallax', 'ruwe', 'phot_g_mean_mag', 'phot_g_mean_flux',
                'bp_rp']

FLAG_COLUMNS = ['non_single_star', 'has_rvs', 'has_epoch_rvs', 'has_epoch_rv',
                'has_xp', 'has_epoch_xp', 'has_epoch_photometry',
                'has_epoch_astrometry', 'has_epoch_image',
                'has_residual_image', 'has_mcmc_gspphot']

AP_TABLES = ['class', 'class_ir', 'xp', 'xp_supp', 'rvs', 'chem', 'emission',
             'hot', 'rvs_epoch', 'xp_epoch']

#: Non-single-star tables, as reported in ``nss_tables``. Those in
#: NSS_SOLUTION_TABLES also contribute their ``solution_type``.
NSS_TABLES = ['nss_two_body_orbit', 'nss_acceleration_astro',
              'nss_multiple_orbits', 'nss_non_linear_spectro',
              'nss_resolved_pair', 'nss_vim_fl', 'nss_masses',
              'nss_multiplicity', 'optical_pair',
              'nss_two_body_orbit_supp', 'nss_acceleration_astro_supp',
              'nss_multiple_orbits_supp', 'nss_resolved_pair_supp',
              'nss_masses_supp']
NSS_SOLUTION_TABLES = ['nss_two_body_orbit', 'nss_acceleration_astro',
                       'nss_multiple_orbits', 'nss_non_linear_spectro',
                       'nss_resolved_pair', 'nss_vim_fl']

#: Variability tables reported in ``vari_tables``: the type-specific tables
#: plus the classifier result. All but the long-period variables are flagged
#: in vari_summary as ``in_vari_<name>``.
VARI_TABLES = ['agn', 'cepheid', 'compact_companion', 'eclipsing_binary',
               'flaring_star', 'long_period_variable', 'microlensing',
               'planetary_transit', 'pms_oscillator', 'rotation_modulation',
               'rrlyrae', 'short_timescale', 'yso', 'classifier_result']
VARI_NOT_IN_SUMMARY = ['long_period_variable']

#: Performance-verification table; not in the draft data model, and possibly
#: published after the main release. Skipped if absent.
EXOPLANET_CANDIDATES_TABLE = 'gaia_exoplanet_candidates'

COLUMN_DESCRIPTIONS = {
    'source_id': 'Gaia DR4 source identifier',
    'ra': 'Gaia DR4 right ascension at the DR4 reference epoch (J2017.5)',
    'dec': 'Gaia DR4 declination at the DR4 reference epoch (J2017.5)',
    'pmra': 'Gaia DR4 proper motion in right ascension (pmra * cos(dec))',
    'pmdec': 'Gaia DR4 proper motion in declination',
    'parallax': 'Gaia DR4 parallax',
    'ruwe': 'Gaia DR4 renormalised unit weight error',
    'phot_g_mean_mag': 'Gaia DR4 G magnitude',
    'bp_rp': 'Gaia DR4 BP - RP colour',
    'ang_dist': 'Separation between target and Gaia source, with the Gaia '
                'position moved to the catalog epoch',
    'pm_corrected': 'Gaia position was moved to the catalog epoch using its '
                    'proper motion',
    'mag_diff': 'Gaia G minus catalog magnitude',
    'n_gaia_1arcsec': 'Number of gaia_source sources within 1 arcsec of the '
                      'target',
    'n_gaia_4arcsec': 'Number of gaia_source sources within 4 arcsec of the '
                      'target',
    'in_1to1': 'This pair is the adopted match in the 1to1 table',
    'contamination': 'Fraction of G flux within 4 arcsec not from the matched '
                     'source (all_source tables)',
    'contamination_gs': 'Fraction of G flux within 4 arcsec not from the '
                        'matched source (gaia_source only)',
    'contam_discrepant': '|contamination - contamination_gs| > {0}'.format(
        CONTAM_DISCREPANT),
    'dr3_source_id': 'DR3 counterpart of the DR4 source (dr3_neighbourhood, '
                     'probable_match, nearest); -1 if none',
    'dr3_ang_dist': 'Separation between the DR4 source and its DR3 '
                    'counterpart',
    'dr3_check_nasa': 'dr3_source_id vs gaia_dr3_id_nasa: agree, disagree, '
                      'no_match (no DR3 counterpart) or no_reference',
    'dr3_source_id_previous': 'DR3 source_id adopted by the previous (DR3) '
                              'pipeline 1to1 table; -1 if none',
    'dr3_check_previous': 'dr3_source_id vs dr3_source_id_previous: agree, '
                          'disagree, no_match or no_reference',
    'tmass_dr4': '2MASS designation of the DR4 source '
                 '(tmass_psc_xsc_best_neighbour)',
    'tmass_check': 'tmass_dr4 vs the catalog 2MASS designation: agree, '
                   'disagree, no_match or no_reference',
    'contested': 'Another target also matched this Gaia source and was '
                 'dropped as farther away',
    'non_single_star': 'Bitmask: 1 astrometric, 2 spectroscopic, 4 eclipsing, '
                       '8 resolved binary',
    'nss_tables': 'Non-single-star tables containing this source',
    'nss_solution_types': 'Non-single-star solution types for this source',
    'exoplanet_candidate_hrd_proba': 'Probability the companion is below 20 '
                                     'Jupiter masses (nss_masses ORBITAL_M1)',
    'lowmass_candidate_hrd_proba': 'Probability the companion is below 80 '
                                   'Jupiter masses (nss_masses ORBITAL_M1)',
    'has_rvs_orbit': 'Source is in rvs_two_body_orbit',
    'has_rvs': 'Mean RVS spectrum: 0 none, 1 S/N<1, 2 S/N<3.5, 3 S/N>=3.5',
    'has_epoch_rvs': 'Epoch RVS spectra: 0 none, 1 very weak, 2 weak (epoch '
                     'RVs), 3 moderate/strong (epoch RVs and vbroad)',
    'has_epoch_rv': 'Epoch radial velocities available',
    'has_xp': 'Mean BP/RP spectrum available',
    'has_epoch_xp': 'Epoch BP/RP spectra available',
    'has_epoch_photometry': 'Epoch photometry available',
    'has_epoch_astrometry': 'Epoch astrometry available',
    'has_epoch_image': 'Epoch images available',
    'has_residual_image': 'Reconstructed 2D image data available',
    'has_mcmc_gspphot': 'GSP-Phot MCMC samples available',
    'ap_tables': 'Astrophysical-parameter tables (ap_*) containing this '
                 'source',
    'has_vari': 'Source is in vari_summary',
    'vari_tables': 'Variability tables (vari_*) containing this source',
    'in_exoplanet_candidates': 'Source is in gaia_exoplanet_candidates',
    'planet_status': 'Best status among the target\'s Kepler/K2 planet signals: '
                     'confirmed, candidate, falsepositive or none',
}

#: ``planet_status`` values, best first. A star gets the best status among
#: its planet signals (see `planet_status`).
PLANET_STATUS = ['confirmed', 'candidate', 'falsepositive', 'none']

#: The continuously updated KOI table (DR25 KOIs plus later dispositions).
CUMULATIVE_KOI_TABLE = 'cumulative'

# ---------------------------------------------------------------------------
# Step 1: targets
# ---------------------------------------------------------------------------


def load_targets(catalog):
    """
    Download the target list for ``catalog`` from the NASA Exoplanet Archive.

    Parameters
    ----------
    catalog : {'kepler', 'k2', 'exoplanets'}

    Returns
    -------
    `~astropy.table.Table`
        One row per target with the identifier columns, coordinates (renamed
        to the catalog's ``ra_col``/``dec_col``) and magnitude. Rows without
        finite coordinates are dropped.
    """
    cfg = CATALOGS[catalog]
    if catalog == 'kepler':
        tbl = get_keplerstellar_table(select='kepid,tm_designation,kepmag,ra,dec')
    elif catalog == 'k2':
        tbl = get_k2targets_table(select='epic_number,tm_name,k2_kepmag,ra,dec')
        # k2targets has one row per campaign; keep one per EPIC
        _, first = np.unique(np.asarray(tbl['epic_number']), return_index=True)
        tbl = tbl[np.sort(first)]
    elif catalog == 'exoplanets':
        tbl = get_confirmed_planets_table_current(
            columns='hostname,pl_letter,ra,dec,sy_vmag,tic_id,'
                    'gaia_dr3_id,gaia_dr2_id')
        tbl.rename_columns(['gaia_dr3_id', 'gaia_dr2_id'],
                           ['gaia_dr3_id_nasa', 'gaia_dr2_id_nasa'])
    else:
        raise ValueError('unknown catalog {0!r}'.format(catalog))

    for old, new in (('ra', cfg['ra_col']), ('dec', cfg['dec_col'])):
        if old in tbl.colnames:
            tbl.rename_column(old, new)

    keep = ([cfg['id_col']] + cfg['other_id_cols']
            + [cfg['ra_col'], cfg['dec_col'], cfg['mag_col']])
    if catalog in ('kepler', 'k2'):
        tbl = join(tbl, planet_status(catalog), keys=cfg['id_col'],
                   join_type='left')
        tbl['planet_status'] = _filled(tbl['planet_status'], 'none', str)
        keep.append('planet_status')
    tbl = tbl[keep]
    ok = (np.isfinite(_filled(tbl[cfg['ra_col']]))
          & np.isfinite(_filled(tbl[cfg['dec_col']])))
    return tbl[ok]



def _epic_number(hostname):
    """EPIC number from a k2pandc ``epic_hostname`` ("EPIC 211390903"), or -1."""
    parts = str(hostname).split()
    if len(parts) < 2 or parts[0] != 'EPIC':
        return -1
    digits = parts[1].split('.')[0]
    return int(digits) if digits.isdigit() else -1


def planet_status(catalog):
    """
    Planet-host status of every Kepler or K2 star with a planet signal.

    Each star gets the best (`PLANET_STATUS`) of the following that applies.

    Kepler:

    * ``confirmed``: ``nconfp > 0`` in the Kepler stellar table;
    * ``candidate``: a KOI in the ``cumulative`` KOI table with
      ``koi_disposition`` CANDIDATE or CONFIRMED. A CONFIRMED KOI alone does
      not make a star confirmed: some are not in the archive's planet tables;
    * ``falsepositive``: ``nkoi > 0``, i.e. every KOI is a false positive.

    K2, from the adopted (``default_flag == 1``) rows of ``k2pandc``, keyed on
    the EPIC number parsed from ``epic_hostname``:

    * ``confirmed``: a planet with ``disposition`` CONFIRMED;
    * ``candidate``: a planet with ``disposition`` CANDIDATE;
    * ``falsepositive``: any other entry (FALSE POSITIVE or REFUTED).

    Parameters
    ----------
    catalog : {'kepler', 'k2'}

    Returns
    -------
    `~astropy.table.Table`
        Columns ``kepid`` or ``epic_number``, and ``planet_status``, one row
        per star with a planet signal. Stars not listed have status ``none``.
    """
    id_col = CATALOGS[catalog]['id_col']
    if catalog == 'kepler':
        stellar = get_keplerstellar_table(select='kepid,nkoi,nconfp')
        kepid = _filled(stellar['kepid'], -1, np.int64)
        nconfp = _filled(stellar['nconfp'], 0, np.int64)
        nkoi = _filled(stellar['nkoi'], 0, np.int64)
        koi = get_tap_table(CUMULATIVE_KOI_TABLE, select='kepid',
                            where="koi_disposition in ('CANDIDATE', 'CONFIRMED')")
        ids = np.concatenate([kepid[nconfp > 0],
                              _filled(koi['kepid'], -1, np.int64),
                              kepid[nkoi > 0]])
        status = np.repeat(['confirmed', 'candidate', 'falsepositive'],
                           [(nconfp > 0).sum(), len(koi), (nkoi > 0).sum()])
    elif catalog == 'k2':
        tbl = get_k2candidates_table()
        tbl = tbl[_filled(tbl['default_flag'], 0, np.int64) == 1]
        ids = np.array([_epic_number(h) for h in tbl['epic_hostname']],
                       dtype=np.int64)
        mapping = {'CONFIRMED': 'confirmed', 'CANDIDATE': 'candidate'}
        status = np.array([mapping.get(str(d).strip().upper(), 'falsepositive')
                           for d in np.ma.filled(np.ma.asarray(tbl['disposition']),
                                                 '')])
    else:
        raise ValueError('no planet status for catalog {0!r}'.format(catalog))
    out = Table({id_col: ids, 'planet_status': status,
                 '_rank': np.array([PLANET_STATUS.index(x) for x in status])})
    out = out[ids > 0]
    out.sort([id_col, '_rank'])
    out = _first_per_group(out, id_col)
    out.remove_column('_rank')
    return out


# ---------------------------------------------------------------------------
# Steps 2-4: archive queries
# ---------------------------------------------------------------------------


def cone_query(cfg, table, columns, radius, extra_join=''):
    """
    ADQL for a cone search around every uploaded target.

    The upload (``tap_upload.targets``) holds the target id and coordinates.
    The separation ``angdist`` is returned in degrees, without any proper
    motion correction.

    Parameters
    ----------
    cfg : dict
        Entry of `CATALOGS`.
    table : str
        Fully qualified archive table, aliased as ``g`` in the query.
    columns : list of str
        Columns to select, qualified with their table alias.
    radius : float
        Cone radius in arcsec.
    extra_join : str, optional
        Further JOIN clause appended to the query.
    """
    return ('SELECT {cols}, t.{id_col},\n'
            '  DISTANCE(t.{ra}, t.{dec}, g.ra, g.dec) AS angdist\n'
            'FROM tap_upload.targets AS t\n'
            'JOIN {table} AS g\n'
            '  ON 1 = CONTAINS(POINT(g.ra, g.dec),\n'
            '                  CIRCLE(t.{ra}, t.{dec}, {radius} / 3600.))\n'
            '{extra_join}').format(
                cols=', '.join(columns), id_col=cfg['id_col'],
                ra=cfg['ra_col'], dec=cfg['dec_col'], table=table,
                radius=radius, extra_join=extra_join).strip()


def gaia_source_query(cfg, schema):
    """ADQL for the ``gaia_source`` cone search."""
    return cone_query(cfg, schema + '.gaia_source',
                      ['g.' + c for c in GAIA_COLUMNS], cfg['cone_radius'])


def all_source_query(cfg, schema):
    """ADQL for the ``all_source_astrometry`` + ``all_source_photometry`` cone
    search used for the contamination estimate."""
    columns = ['g.source_id', 'g.ra', 'g.dec', 'g.ref_epoch', 'g.pmra',
               'g.pmdec', 'g.quality_flag', 'g.raw_g_mean_mag',
               'p.phot_g_mean_mag']
    join_phot = ('LEFT OUTER JOIN {0}.all_source_photometry AS p\n'
                 '  ON p.source_id = g.source_id').format(schema)
    return cone_query(cfg, schema + '.all_source_astrometry', columns,
                      ALLSOURCE_RADIUS, extra_join=join_phot)


def lookup_query(schema, table, columns=()):
    """
    ADQL that joins the uploaded ``tap_upload.ids`` (a single ``source_id``
    column) against ``schema.table`` and returns ``source_id`` plus
    ``columns``.
    """
    cols = ''.join(', x.' + c for c in columns)
    return ('SELECT t.source_id{0}\n'
            'FROM tap_upload.ids AS t\n'
            'JOIN {1}.{2} AS x ON x.source_id = t.source_id').format(
                cols, schema, table)


def ancillary_queries(schema):
    """
    ADQL for the ancillary-data lookups, keyed by archive table name.

    Each query joins the uploaded ``tap_upload.ids`` (a single ``source_id``
    column) against one table and returns ``source_id`` plus any columns
    needed to summarize it.
    """
    def lookup(table, columns=()):
        return lookup_query(schema, table, columns)

    queries = {
        'all_source_flags': lookup(
            'all_source_flags',
            FLAG_COLUMNS + ['in_ap_' + n for n in AP_TABLES]),
        'vari_summary': lookup(
            'vari_summary',
            ['in_vari_' + n for n in VARI_TABLES
             if n not in VARI_NOT_IN_SUMMARY]),
        'rvs_two_body_orbit': lookup('rvs_two_body_orbit'),
    }
    for name in VARI_NOT_IN_SUMMARY:
        queries['vari_' + name] = lookup('vari_' + name)
    for table in NSS_TABLES:
        if table in NSS_SOLUTION_TABLES:
            columns = ['solution_type']
        elif table == 'nss_masses':
            columns = ['combination_method', 'exoplanet_candidate_hrd_proba',
                       'lowmass_candidate_hrd_proba']
        else:
            columns = []
        queries[table] = lookup(table, columns)
    queries[EXOPLANET_CANDIDATES_TABLE] = lookup(EXOPLANET_CANDIDATES_TABLE)
    return queries


def validation_queries(cfg, schema):
    """
    ADQL for the debug-table lookups, keyed by archive table name: DR4's own
    match to DR3 and, for catalogs with a 2MASS designation, to 2MASS.
    """
    queries = {'dr3_neighbourhood': lookup_query(
        schema, 'dr3_neighbourhood',
        ['dr3_source_id', 'angular_distance', 'probable_match'])}
    if cfg['tmass_col']:
        queries['tmass_psc_xsc_best_neighbour'] = lookup_query(
            schema, 'tmass_psc_xsc_best_neighbour', ['original_ext_source_id'])
    return queries


def table_exists(name):
    """Whether the Gaia archive serves table ``name`` (``schema.table``)."""
    from astroquery.gaia import Gaia
    try:
        Gaia.load_table(name, verbose=False)
    except Exception:
        return False
    return True


def run_ancillary_queries(source_ids, schema, chunk_size=200000):
    """
    Run `ancillary_queries` for ``source_ids``.

    Returns a dict of result tables keyed by archive table name. Tables that
    the archive does not serve are reported and returned as `None`.
    """
    from gaia_crossmatch import run_upload_query

    ids = Table({'source_id': np.unique(source_ids)})
    results = {}
    for table, query in ancillary_queries(schema).items():
        if not table_exists(schema + '.' + table):
            warnings.warn('{0}.{1} is not available; skipping'.format(
                schema, table))
            results[table] = None
            continue
        print('querying {0} for {1} sources ...'.format(table, len(ids)))
        results[table] = run_upload_query(query, ids, upload_name='ids',
                                          chunk_size=chunk_size)
    return results


# ---------------------------------------------------------------------------
# Step 5: combine
# ---------------------------------------------------------------------------


def _filled(col, fill=np.nan, dtype=float):
    """Column values as a plain array, with masked entries set to ``fill``."""
    return np.ma.filled(np.ma.asarray(col).astype(dtype), fill)


def _first_per_group(tbl, key):
    """Rows of ``tbl`` holding the first occurrence of each value of ``key``."""
    _, first = np.unique(np.asarray(tbl[key]), return_index=True)
    return tbl[np.sort(first)]


def match_separations(cone, targets, cfg):
    """
    Join cone-search results to their targets and compute match quantities.

    The Gaia position is moved from its reference epoch to the catalog epoch
    (``cfg['epoch']``) along its proper motion before computing the separation.
    Sources without a proper motion are used at their DR4 position.

    Parameters
    ----------
    cone : `~astropy.table.Table`
        Cone-search result with ``ra``, ``dec``, ``ref_epoch``, ``pmra``,
        ``pmdec`` and the target id column.
    targets : `~astropy.table.Table`
        Output of `load_targets`.
    cfg : dict
        Entry of `CATALOGS`.

    Returns
    -------
    `~astropy.table.Table`
        ``cone`` joined to ``targets``, with ``ang_dist`` (arcsec),
        ``pm_corrected`` and ``mag_diff`` (if the cone has G magnitudes),
        sorted by target and separation.
    """
    tbl = join(cone, targets, keys=cfg['id_col'])

    pmra = _filled(tbl['pmra'])
    pmdec = _filled(tbl['pmdec'])
    has_pm = np.isfinite(pmra) & np.isfinite(pmdec)
    dt = cfg['epoch'] - _filled(tbl['ref_epoch'])     # yr
    dra = np.where(has_pm, pmra * dt, 0.)             # mas, along RA
    ddec = np.where(has_pm, pmdec * dt, 0.)           # mas
    gaia = SkyCoord(_filled(tbl['ra']), _filled(tbl['dec']), unit='deg')
    moved = gaia.directional_offset_by(np.arctan2(dra, ddec) * u.rad,
                                       np.hypot(dra, ddec) * u.mas)
    target = SkyCoord(_filled(tbl[cfg['ra_col']]), _filled(tbl[cfg['dec_col']]),
                      unit='deg')

    tbl['ang_dist'] = target.separation(moved).arcsec
    tbl['ang_dist'].unit = u.arcsec
    tbl['pm_corrected'] = has_pm
    if 'phot_g_mean_mag' in tbl.colnames and cfg['mag_col'] in tbl.colnames:
        tbl['mag_diff'] = (_filled(tbl['phot_g_mean_mag'])
                           - _filled(tbl[cfg['mag_col']]))
        tbl['mag_diff'].unit = u.mag
    tbl.sort([cfg['id_col'], 'ang_dist'])
    return tbl


def count_within(ids, sep, radius):
    """For each row, the number of rows with the same id within ``radius``."""
    _, inverse = np.unique(np.asarray(ids), return_inverse=True)
    counts = np.bincount(inverse, weights=np.asarray(sep) <= radius)
    return counts[inverse].astype(np.int16)


def select_one_to_one(matches, cfg):
    """
    Adopt one Gaia source per target.

    The adopted source is the nearest one within ``cfg['match_radius']`` whose
    G magnitude agrees with the catalog magnitude to within `MAX_MAG_DIFF`.
    If several hosts (``cfg['host_col']``) adopt the same Gaia source, it is
    kept only for the nearest host and flagged as ``contested``.

    Blends are not removed here; see `contamination`.

    Parameters
    ----------
    matches : `~astropy.table.Table`
        Output of `match_separations` for ``gaia_source``.
    cfg : dict
        Entry of `CATALOGS`.

    Returns
    -------
    `~astropy.table.Table`
        One row per matched target.
    """
    sep = np.asarray(matches['ang_dist'])
    dmag = np.abs(_filled(matches['mag_diff']))
    ok = (sep <= cfg['match_radius']) & (dmag <= MAX_MAG_DIFF)   # NaN fails

    best = matches[ok]
    best.sort([cfg['id_col'], 'ang_dist'])
    best = _first_per_group(best, cfg['id_col'])

    # resolve one Gaia source claimed by more than one host
    best.sort(['source_id', 'ang_dist'])
    sid = np.asarray(best['source_id'])
    host = np.asarray(best[cfg['host_col']]).astype(str)
    sids, first, inverse = np.unique(sid, return_index=True,
                                     return_inverse=True)
    winner = host[first][inverse]                 # nearest host per source
    pair = np.char.add(np.char.add(sid.astype(str), ' '), host)
    _, first_pair = np.unique(pair, return_index=True)  # distinct (source, host)
    n_hosts = np.bincount(np.searchsorted(sids, sid[first_pair]),
                          minlength=len(sids))
    best['contested'] = n_hosts[inverse] > 1
    best = best[host == winner]

    best.sort(cfg['id_col'])
    return best


def contamination(cone, best, id_col, flux, radius=CONTAM_RADIUS):
    """
    Fraction of the flux near each target that is not from its matched source.

    ::

        contamination = 1 - flux(matched source) / sum(flux within radius)

    Parameters
    ----------
    cone : `~astropy.table.Table`
        Neighbours of each target, with ``id_col``, ``source_id`` and
        ``ang_dist``.
    best : `~astropy.table.Table`
        One-to-one matches, with ``id_col`` and ``source_id``.
    id_col : str
        Target identifier column.
    flux : array-like
        Flux of each row of ``cone`` in any consistent unit; NaN counts as 0.
    radius : float
        Aperture radius in arcsec.

    Returns
    -------
    `~numpy.ndarray`
        Contamination for each row of ``best``; NaN if there is no flux.
    """
    near = np.asarray(cone['ang_dist']) <= radius
    flux = np.nan_to_num(np.asarray(flux, dtype=float)[near])
    row_of = {t: i for i, t in enumerate(np.asarray(best[id_col]))}
    idx = np.array([row_of.get(t, -1) for t in np.asarray(cone[id_col])[near]],
                   dtype=int)
    keep = idx >= 0
    idx, flux = idx[keep], flux[keep]
    is_match = (np.asarray(cone['source_id'])[near][keep]
                == np.asarray(best['source_id'])[idx])

    total = np.bincount(idx, weights=flux, minlength=len(best))
    matched = np.bincount(idx, weights=flux * is_match, minlength=len(best))
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(total > 0, 1. - matched / total, np.nan)


def check_contamination(best):
    """Print a comparison of the all_source and gaia_source contamination."""
    diff = best['contamination'] - best['contamination_gs']
    diff = diff[np.isfinite(diff)]
    print('contamination check (all_source - gaia_source), {0} targets:'
          .format(len(diff)))
    print('  median |difference| = {0:.4f}'.format(np.median(np.abs(diff))))
    print('  fraction > 0.05     = {0:.4f}'.format(np.mean(np.abs(diff) > 0.05)))
    print('  discrepant (> {0})  = {1}'.format(
        CONTAM_DISCREPANT, int(np.sum(best['contam_discrepant']))))
    n_low = int(np.sum(diff < -0.01))
    if n_low:
        warnings.warn('{0} targets have lower all_source than gaia_source '
                      'contamination; all_source should include every '
                      'gaia_source neighbour'.format(n_low))


def _members_string(source_ids, members):
    """
    Comma-separated labels for each source.

    ``members`` maps a label to the source ids it applies to; labels appear in
    the order of ``members``.
    """
    row_of = {s: i for i, s in enumerate(source_ids)}
    labels = [[] for _ in source_ids]
    for label, ids in members.items():
        for s in np.unique(ids):
            if s in row_of:
                labels[row_of[s]].append(label)
    return np.array([','.join(lab) for lab in labels])


def _ids(result, mask=None):
    """Source ids in a query result (empty if the result is missing)."""
    if result is None:
        return np.array([], dtype=np.int64)
    ids = np.asarray(result['source_id'])
    return ids if mask is None else ids[np.asarray(mask)]


def summarize_ancillary(source_ids, results):
    """
    Combine the ancillary query results into one row per source.

    Parameters
    ----------
    source_ids : array-like
        DR4 source ids to summarize.
    results : dict
        Output of `run_ancillary_queries`.

    Returns
    -------
    `~astropy.table.Table`
        ``source_id`` plus the ancillary output columns.
    """
    source_ids = np.unique(source_ids)
    anc = Table({'source_id': source_ids})

    # data-product flags
    flags = results['all_source_flags']
    flags = flags[['source_id'] + FLAG_COLUMNS
                  + ['in_ap_' + n for n in AP_TABLES]]
    anc = join(anc, flags, keys='source_id', join_type='left')
    anc.sort('source_id')
    for name in FLAG_COLUMNS:
        if name in ('non_single_star',):
            anc[name] = _filled(anc[name], 0, np.int16)
        elif name in ('has_rvs', 'has_epoch_rvs'):
            anc[name] = _filled(anc[name], 0, np.uint8)
        else:
            anc[name] = _filled(anc[name], False, bool)
    anc['ap_tables'] = _members_string(source_ids, {
        n: _ids(flags, _filled(flags['in_ap_' + n], False, bool))
        for n in AP_TABLES})
    anc.remove_columns(['in_ap_' + n for n in AP_TABLES])

    # non-single stars
    anc['nss_tables'] = _members_string(source_ids, {
        t.replace('nss_', '', 1): _ids(results[t]) for t in NSS_TABLES})
    solutions = [results[t] for t in NSS_SOLUTION_TABLES
                 if results[t] is not None and len(results[t])]
    stype_ids = np.concatenate([_ids(r) for r in solutions] or [[]])
    stypes = np.concatenate([np.asarray(r['solution_type']).astype(str)
                             for r in solutions] or [[]])
    anc['nss_solution_types'] = _members_string(source_ids, {
        s: stype_ids[stypes == s] for s in np.unique(stypes)})

    masses = results['nss_masses']
    for name in ('exoplanet_candidate_hrd_proba', 'lowmass_candidate_hrd_proba'):
        anc[name] = np.full(len(anc), np.nan, dtype=np.float32)
    if masses is not None:
        m1 = masses[np.asarray(masses['combination_method']).astype(str)
                    == 'ORBITAL_M1']
        rows = np.searchsorted(source_ids, np.asarray(m1['source_id']))
        for name in ('exoplanet_candidate_hrd_proba',
                     'lowmass_candidate_hrd_proba'):
            anc[name][rows] = _filled(m1[name])

    anc['has_rvs_orbit'] = np.isin(source_ids, _ids(results['rvs_two_body_orbit']))

    # variability
    vari = results['vari_summary']
    anc['has_vari'] = np.isin(source_ids, _ids(vari))
    members = {}
    for n in VARI_TABLES:
        if n in VARI_NOT_IN_SUMMARY:
            members[n] = _ids(results['vari_' + n])
        elif vari is not None:
            members[n] = _ids(vari, _filled(vari['in_vari_' + n], False, bool))
    anc['vari_tables'] = _members_string(source_ids, members)

    # exoplanet candidates; FITS has no null boolean, so the column is left
    # out entirely when the table was not available
    cand = results.get(EXOPLANET_CANDIDATES_TABLE)
    if cand is not None:
        anc['in_exoplanet_candidates'] = np.isin(source_ids, _ids(cand))
    return anc


def output_columns(cfg, one_to_one=False):
    """Ordered output column names for a radius table or the 1to1 table."""
    cols = ([cfg['id_col']] + cfg['other_id_cols']
            + [cfg['ra_col'], cfg['dec_col'], cfg['mag_col'], 'planet_status']
            + ['source_id', 'ra', 'dec', 'pmra', 'pmdec', 'parallax', 'ruwe',
               'phot_g_mean_mag', 'bp_rp']
            + ['ang_dist', 'pm_corrected', 'mag_diff',
               'n_gaia_1arcsec', 'n_gaia_4arcsec'])
    if one_to_one:
        cols += ['contamination', 'contested']
    else:
        cols += ['in_1to1']
    cols += (['non_single_star', 'nss_tables', 'nss_solution_types',
              'exoplanet_candidate_hrd_proba', 'lowmass_candidate_hrd_proba',
              'has_rvs_orbit']
             + [c for c in FLAG_COLUMNS if c != 'non_single_star']
             + ['ap_tables', 'has_vari', 'vari_tables',
                'in_exoplanet_candidates'])
    return cols


def _finalize(tbl, cfg, catalog, columns):
    """Select and order ``columns``, and attach units and descriptions.

    Columns missing from ``tbl`` are skipped (e.g. in_exoplanet_candidates
    when that table was not available, or planet_status for exoplanets).
    """
    tbl = tbl[[c for c in columns if c in tbl.colnames]]
    name = {'kepler': 'KIC', 'k2': 'EPIC', 'exoplanets': 'NASA Exoplanet '
            'Archive pscomppars'}[catalog]
    descriptions = dict(COLUMN_DESCRIPTIONS)
    descriptions[cfg['ra_col']] = '{0} right ascension (epoch J{1})'.format(
        name, cfg['epoch'])
    descriptions[cfg['dec_col']] = '{0} declination (epoch J{1})'.format(
        name, cfg['epoch'])
    descriptions[cfg['mag_col']] = '{0} magnitude'.format(name)
    units = {cfg['ra_col']: u.deg, cfg['dec_col']: u.deg, cfg['mag_col']: u.mag,
             'ra': u.deg, 'dec': u.deg, 'pmra': u.mas / u.yr,
             'pmdec': u.mas / u.yr, 'parallax': u.mas, 'phot_g_mean_mag': u.mag,
             'bp_rp': u.mag, 'ang_dist': u.arcsec, 'mag_diff': u.mag,
             'dr3_ang_dist': u.mas}
    for col in tbl.colnames:
        if col in units:
            tbl[col].unit = units[col]
        if col in descriptions:
            tbl[col].description = descriptions[col]
    tbl.meta = {'CATALOG': catalog, 'GAIA_DR': 'DR4',
                'CAT_EPOC': cfg['epoch'], 'GAIA_EPO': 2017.5}
    return tbl


def _gaia_id(values):
    """Integer Gaia ids from e.g. ``'Gaia DR3 123'`` or ``123``; -1 if none."""
    out = []
    for v in np.ma.filled(np.ma.asarray(values).astype(str), ''):
        token = v.split()[-1] if v.split() else ''
        out.append(int(token) if token.isdigit() else -1)
    return np.array(out, dtype=np.int64)


def _tmass_id(values):
    """Normalized 2MASS designations (``'2MASS J...'`` -> digits); '' if none."""
    out = []
    for v in np.ma.filled(np.ma.asarray(values).astype(str), ''):
        v = v.strip().upper()
        v = v[5:].strip() if v.startswith('2MASS') else v
        v = v[1:] if v.startswith('J') else v
        out.append('' if v in ('', '--', 'NAN') else v)
    return np.array(out)


def compare_ids(ours, reference, missing):
    """
    Compare two id arrays elementwise.

    Returns 'no_reference' where ``reference`` is ``missing``, 'no_match'
    where ``ours`` is ``missing``, and otherwise 'agree' or 'disagree'.
    """
    ours, reference = np.asarray(ours), np.asarray(reference)
    check = np.where(ours == reference, 'agree', 'disagree')
    check = np.where(ours == missing, 'no_match', check)
    return np.where(reference == missing, 'no_reference', check).astype('U12')


def _lookup(source_ids, table, column, missing):
    """Value of ``column`` in ``table`` for each of ``source_ids``."""
    values = dict(zip(np.asarray(table['source_id']).tolist(),
                      np.asarray(table[column]).tolist()))
    return np.array([values.get(s, missing)
                     for s in np.asarray(source_ids).tolist()])


def make_debug(best, cfg, validation, previous=None):
    """
    Validation checks of the one-to-one matches.

    Parameters
    ----------
    best : `~astropy.table.Table`
        One-to-one matches with both contamination columns.
    cfg : dict
        Entry of `CATALOGS`.
    validation : dict
        Results of `validation_queries`, keyed by archive table name.
    previous : `~astropy.table.Table`, optional
        The previous (DR3) pipeline 1to1 table, with the target id column and
        its DR3 ``source_id``.

    Returns
    -------
    `~astropy.table.Table`
        One row per one-to-one match.
    """
    id_col = cfg['id_col']
    debug = best[[id_col, 'source_id', 'ang_dist', 'mag_diff', 'contamination',
                  'contamination_gs', 'contam_discrepant']]
    sid = np.asarray(debug['source_id'])

    # DR4 -> DR3: the nearest probable match
    dr3 = validation['dr3_neighbourhood']
    dr3 = dr3[_filled(dr3['probable_match'], False, bool)]
    dr3.sort(['source_id', 'angular_distance'])
    dr3 = _first_per_group(dr3, 'source_id')
    debug['dr3_source_id'] = _lookup(sid, dr3, 'dr3_source_id', -1)
    debug['dr3_ang_dist'] = _lookup(sid, dr3, 'angular_distance', np.nan)

    if 'gaia_dr3_id_nasa' in best.colnames:
        debug['gaia_dr3_id_nasa'] = best['gaia_dr3_id_nasa']
        debug['dr3_check_nasa'] = compare_ids(
            debug['dr3_source_id'], _gaia_id(best['gaia_dr3_id_nasa']), -1)

    if previous is not None:
        prev = dict(zip(np.asarray(previous[id_col]).tolist(),
                        np.asarray(previous['source_id']).tolist()))
        debug['dr3_source_id_previous'] = np.array(
            [prev.get(t, -1) for t in np.asarray(debug[id_col]).tolist()],
            dtype=np.int64)
        debug['dr3_check_previous'] = compare_ids(
            debug['dr3_source_id'], debug['dr3_source_id_previous'], -1)

    if cfg['tmass_col']:
        tmass = validation['tmass_psc_xsc_best_neighbour']
        debug[cfg['tmass_col']] = best[cfg['tmass_col']]
        debug['tmass_dr4'] = _tmass_id(
            _lookup(sid, tmass, 'original_ext_source_id', ''))
        debug['tmass_check'] = compare_ids(
            debug['tmass_dr4'], _tmass_id(best[cfg['tmass_col']]), '')

    for col in debug.colnames:
        if col.endswith('_check') or '_check_' in col:
            values, counts = np.unique(debug[col], return_counts=True)
            print('{0}: {1}'.format(col, ', '.join(
                '{0} {1}'.format(n, v) for v, n in zip(values, counts))))
    return debug


def make_products(catalog, targets, gaia_cone, all_cone, ancillary,
                  validation, previous=None):
    """
    Build the radius tables and the 1to1 table.

    Parameters
    ----------
    catalog : str
        Key of `CATALOGS`.
    targets : `~astropy.table.Table`
        Output of `load_targets`.
    gaia_cone, all_cone : `~astropy.table.Table`
        Results of the ``gaia_source`` and ``all_source`` cone searches.
    ancillary : `~astropy.table.Table`
        Output of `summarize_ancillary`.
    validation : dict
        Results of `validation_queries`, keyed by archive table name.
    previous : `~astropy.table.Table`, optional
        The previous (DR3) pipeline 1to1 table, for the debug table.

    Returns
    -------
    products : dict
        Output tables keyed by file suffix (``'20arcsec'``, ..., ``'1to1'``,
        ``'debug'``).
    """
    cfg = CATALOGS[catalog]
    id_col = cfg['id_col']

    cone = match_separations(gaia_cone, targets, cfg)
    sep = np.asarray(cone['ang_dist'])
    cone['n_gaia_1arcsec'] = count_within(cone[id_col], sep, 1.)
    cone['n_gaia_4arcsec'] = count_within(cone[id_col], sep, 4.)
    matches = join(cone[sep <= max(cfg['radii'])], ancillary,
                   keys='source_id', join_type='left')
    matches.sort([id_col, 'ang_dist'])

    best = select_one_to_one(matches, cfg)

    # contamination from all sources, and from gaia_source as a check
    neighbours = match_separations(all_cone, targets, cfg)
    quality = _filled(neighbours['quality_flag'], 0, np.int64)
    neighbours = neighbours[(quality & BAD_QUALITY_BITS) == 0]
    gmag = _filled(neighbours['phot_g_mean_mag'])
    gmag = np.where(np.isfinite(gmag), gmag, _filled(neighbours['raw_g_mean_mag']))
    best['contamination'] = contamination(neighbours, best, id_col,
                                          10 ** (-0.4 * gmag))
    best['contamination_gs'] = contamination(
        cone, best, id_col, _filled(cone['phot_g_mean_flux']))
    best['contam_discrepant'] = (np.abs(best['contamination']
                                        - best['contamination_gs'])
                                 > CONTAM_DISCREPANT)
    check_contamination(best)

    adopted = set(zip(np.asarray(best[id_col]).tolist(),
                      np.asarray(best['source_id']).tolist()))
    matches['in_1to1'] = [pair in adopted for pair in
                          zip(np.asarray(matches[id_col]).tolist(),
                              np.asarray(matches['source_id']).tolist())]

    products = {}
    for r in cfg['radii']:
        sub = matches[np.asarray(matches['ang_dist']) <= r]
        products['{0:g}arcsec'.format(r)] = _finalize(
            sub, cfg, catalog, output_columns(cfg))
    products['1to1'] = _finalize(best, cfg, catalog,
                                 output_columns(cfg, one_to_one=True))
    debug = make_debug(best, cfg, validation, previous)
    products['debug'] = _finalize(debug, cfg, catalog, debug.colnames)
    return products


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

STEPS = ['targets', 'gaia', 'allsource', 'ancillary', 'validation', 'combine']


def run(catalog, steps=STEPS, data_dir='../data/', schema='gaiadr4',
        skip_existing=False, chunk_size=25000):
    """Run the requested ``steps`` for ``catalog``; see the module docstring."""
    from gaia_crossmatch import run_upload_query

    cfg = CATALOGS[catalog]

    def path(name):
        return os.path.join(data_dir, '{0}_dr4_{1}'.format(catalog, name))

    files = dict(targets=path('targets.ecsv'),
                 gaia=path('gaia_source_cone.fits'),
                 allsource=path('all_source_cone.fits'),
                 ancillary=path('ancillary.fits'),
                 validation=path('dr3_neighbourhood.fits'))
    validation_files = {t: path(t + '.fits')
                        for t in validation_queries(cfg, schema)}
    # the previous (DR3) pipeline's 1to1 table, if present
    previous_file = os.path.join(data_dir, '{0}_dr3_1to1.fits'.format(catalog))

    def todo(step):
        if step not in steps:
            return False
        if skip_existing and os.path.exists(files[step]):
            print('reusing {0}'.format(files[step]))
            return False
        return True

    if todo('targets'):
        load_targets(catalog).write(files['targets'], overwrite=True)

    targets = Table.read(files['targets'])
    upload = targets[[cfg['id_col'], cfg['ra_col'], cfg['dec_col']]]

    if todo('gaia'):
        print('cone search of gaia_source around {0} targets ...'.format(
            len(upload)))
        run_upload_query(gaia_source_query(cfg, schema), upload,
                         upload_name='targets', chunk_size=chunk_size
                         ).write(files['gaia'], overwrite=True)

    if todo('allsource'):
        print('cone search of all_source around {0} targets ...'.format(
            len(upload)))
        run_upload_query(all_source_query(cfg, schema), upload,
                         upload_name='targets', chunk_size=chunk_size
                         ).write(files['allsource'], overwrite=True)

    if todo('ancillary'):
        matches = match_separations(Table.read(files['gaia']), targets, cfg)
        near = np.asarray(matches['ang_dist']) <= max(cfg['radii'])
        source_ids = np.unique(np.asarray(matches['source_id'][near]))
        results = run_ancillary_queries(source_ids, schema)
        summarize_ancillary(source_ids, results).write(files['ancillary'],
                                                       overwrite=True)

    if todo('validation'):
        matches = match_separations(Table.read(files['gaia']), targets, cfg)
        ids = Table({'source_id': np.unique(np.asarray(
            select_one_to_one(matches, cfg)['source_id']))})
        for table, query in validation_queries(cfg, schema).items():
            print('querying {0} for {1} sources ...'.format(table, len(ids)))
            run_upload_query(query, ids, upload_name='ids', chunk_size=200000
                             ).write(validation_files[table], overwrite=True)

    if 'combine' in steps:
        validation = {t: Table.read(f) for t, f in validation_files.items()}
        previous = None
        if os.path.exists(previous_file):
            previous = Table.read(previous_file)
            previous = previous[[cfg['id_col'], 'source_id']]
        else:
            print('note: {0} not found; skipping the comparison with the '
                  'previous DR3 cross-match'.format(previous_file))
        products = make_products(catalog, targets, Table.read(files['gaia']),
                                 Table.read(files['allsource']),
                                 Table.read(files['ancillary']),
                                 validation, previous)
        for suffix, tbl in products.items():
            out = path(suffix + '.fits')
            tbl.write(out, overwrite=True)
            print('{0} rows, {1} targets -> {2}'.format(
                len(tbl), len(np.unique(np.asarray(tbl[cfg['id_col']]))), out))


def print_queries(catalog, schema='gaiadr4'):
    """Print every ADQL query the pipeline would run for ``catalog``."""
    cfg = CATALOGS[catalog]
    queries = {'gaia_source cone': gaia_source_query(cfg, schema),
               'all_source cone': all_source_query(cfg, schema)}
    queries.update(ancillary_queries(schema))
    queries.update(validation_queries(cfg, schema))
    for name, query in queries.items():
        print('-- {0}\n{1}\n'.format(name, query))


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--catalog', required=True, choices=sorted(CATALOGS))
    ap.add_argument('--steps', nargs='+', choices=STEPS, default=STEPS,
                    help='steps to run (default: all)')
    ap.add_argument('--data-dir', default='../data/')
    ap.add_argument('--schema', default='gaiadr4',
                    help='Gaia archive schema (default: gaiadr4)')
    ap.add_argument('--skip-existing', action='store_true',
                    help='reuse intermediate files already on disk')
    ap.add_argument('--chunk-size', type=int, default=25000,
                    help='targets per cone-search upload (default: 25000)')
    ap.add_argument('--login', action='store_true',
                    help='log in to the Gaia archive (recommended for '
                         'kepler/k2)')
    ap.add_argument('--user')
    ap.add_argument('--credentials-file')
    ap.add_argument('--dry-run', action='store_true',
                    help='print the ADQL queries and exit')
    args = ap.parse_args()

    if args.dry_run:
        print_queries(args.catalog, args.schema)
        return
    if args.login:
        from gaia_crossmatch import login_to_gaia
        login_to_gaia(user=args.user, credentials_file=args.credentials_file)
    run(args.catalog, steps=args.steps, data_dir=args.data_dir,
        schema=args.schema, skip_existing=args.skip_existing,
        chunk_size=args.chunk_size)


if __name__ == '__main__':
    main()
