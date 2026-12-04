"""
Cross-match the Kepler, K2 and confirmed-exoplanet target lists with Gaia DR4.

The pipeline runs in steps, each of which writes an intermediate file under
``--data-dir`` so that any step can be re-run on its own:

``targets``
    Download the target list from the NASA Exoplanet Archive. Kepler and K2
    targets are labelled with ``nasa_planet_status`` (confirmed / candidate /
    falsepositive / none) from the Kepler stellar and KOI tables and the K2
    planets-and-candidates table; exoplanet hosts are all ``confirmed``.
``gaia``
    Cone search ``gaia_source`` around every target. Sources whose
    gaia_source proper motion is null (e.g. astrometry from a non-single-star
    solution) get the all_source_astrometry proper motion for the epoch
    correction. Targets with no match are then also matched against the
    all_source sources that are not in gaia_source.
``ancillary``
    Look up which other DR4 data products exist for each matched source.
``validation``
    Look up DR4's own DR3 and 2MASS counterparts of the matched sources,
    for the debug table.
``combine``
    Compute separations, select one-to-one matches and write the products.

By default the Gaia steps read the local DR4 copy in
``/mnt/ceph/users/gaia/dr4`` (``--backend local``, see ``gaia_local.py``);
``--backend archive`` runs the same lookups as ADQL jobs on the ESA archive.

Products (under ``--data-dir``, default ``/mnt/ceph/users/mbedell/gaia-kepler``):

* ``<catalog>_dr4_<r>arcsec.fits``: every target / Gaia source pair within
  ``r`` arcsec (20, 4 and 1 arcsec for Kepler and K2; 1 arcsec for exoplanets).
* ``<catalog>_dr4_1to1.fits``: one vetted Gaia DR4 source per target.
* ``<catalog>_dr4_debug.fits``: validation checks of the 1to1 matches; not
  meant for users of the cross-match.

Usage::

    python dr4_match.py --catalog exoplanets --list-tables  # where tables are
    python dr4_match.py --catalog kepler
    python dr4_match.py --catalog exoplanets --steps combine
    python dr4_match.py --catalog kepler --backend archive --login
    python dr4_match.py --catalog k2 --dry-run    # print the ADQL and exit

Table and column names follow the draft Gaia DR4 data model (June 2026).
"""

import argparse
import os
import time
import warnings

import numpy as np
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table, join, vstack

from nasa_tables import (get_keplerstellar_table, get_k2targets_table,
                         get_confirmed_planets_table_current, get_tap_table,
                         get_k2candidates_table)

__all__ = ['CATALOGS', 'load_targets', 'cone_query', 'ancillary_specs',
           'validation_specs', 'ancillary_queries', 'validation_queries',
           'ArchiveBackend', 'LocalBackend', 'run_lookups', 'match_separations', 'select_one_to_one',
           'contamination', 'summarize_ancillary', 'compare_ids', 'make_debug',
           'planet_status', 'gaia_planet_status',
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
#: so that high proper-motion sources survive the epoch correction (30 arcsec
#: covers 15 arcsec/yr between J2015.5 and J2017.5).
#:
#: Optional ``fallback_epochs``: targets without a 1to1 match at ``epoch``
#: are cone searched again out to ``fallback_cone_radius`` and retried with
#: their position taken to be at each of these epochs in turn (see
#: `assign_epochs`); the epoch used is reported as ``catalog_epoch``.
#: Targets dropped as contested at ``epoch`` are not retried.
CATALOGS = {
    'kepler': dict(
        id_col='kepid', host_col='kepid', other_id_cols=['tm_designation'],
        tmass_col='tm_designation',
        ra_col='ra_kic', dec_col='dec_kic', mag_col='kepmag',
        epoch=2000.0, cone_radius=30.0, match_radius=4.0,
        radii=[20.0, 4.0, 1.0],
        # see `select_one_to_one`: beyond this, several candidates are
        # decided by the 2MASS position
        tmass_sep=3.0),
    'k2': dict(
        id_col='epic_number', host_col='epic_number', other_id_cols=['tm_name'],
        tmass_col='tm_name',
        ra_col='ra_epic', dec_col='dec_epic', mag_col='k2_kepmag',
        epoch=2000.0, cone_radius=30.0, match_radius=4.0,
        radii=[20.0, 4.0, 1.0],
        # as for kepler; EPIC positions are less reliable than KIC ones
        tmass_sep=2.0,
        # see the exoplanets entry; hosts are EPIC numbers (as strings)
        manual_matches={
            # TRAPPIST-1: the EPIC Kp (12.9) is far too bright for this M8
            # dwarf (G = 15.6), so the magnitude check fails
            '246199087': 2635476908753563008,
        }),
    'exoplanets': dict(
        id_col='pl_name', host_col='hostname', tmass_col=None,
        other_id_cols=['hostname', 'tic_id', 'gaia_dr3_id_nasa',
                       'gaia_dr2_id_nasa'],
        ra_col='ra_nasa', dec_col='dec_nasa', mag_col='sy_vmag',
        # V band: the magnitude check allows for red stars' V - G
        # (see `allowed_mag_diff`)
        mag_band='V',
        epoch=2015.5, cone_radius=30.0, match_radius=1.0,
        radii=[1.0],
        # some NExScI positions are J2000, not Gaia-based: targets with no
        # match at ``epoch`` get a wider cone and are retried at these epochs
        fallback_epochs=[2000.0], fallback_cone_radius=200.0,
        # host -> DR4 source_id, or (source_id, catalog epoch), overriding
        # the automatic match (see `select_one_to_one`); reported as
        # match_type = 'manual'
        manual_matches={
            # resolved pair with one NExScI position and the system V for
            # both: A is the G = 8.4 primary, B the G = 11.6 companion 0.3"
            # away (same parallax)
            'HD 41004 A': 4794830231453653888,
            'HD 41004 B': 4794830231453653891,
            # NExScI positions at ~J1998, not J2000 (0.8" and 1.0" there)
            'GJ 411': (762815470562110464, 1998.0),
            'G 268-110': (2358022227591374336, 1998.0),
        }),
}

#: The Gaia release being matched, recorded in the output headers.
RELEASE = dict(tag='dr4', name='DR4', epoch=2017.5)

CONTAM_RADIUS = 4.0       # arcsec; ~1 Kepler pixel
#: arcsec; apertures (centred on the target's catalog position) of the
#: contamination_<r>arcsec columns
CONTAM_RADII = (1.0, CONTAM_RADIUS, 20.0)
MAX_MAG_DIFF = 2.0        # mag; |G - catalog mag| allowed in the 1to1 match
#: arcsec; candidates for the 1to1 match whose separations from the target
#: differ by no more than this (roughly the catalog position uncertainty) are
#: treated as equally near, and the one whose G best agrees with the catalog
#: magnitude is adopted (see `select_one_to_one`)
TIE_SEP = 0.1
#: Optional ``tmass_sep`` (arcsec) in a `CATALOGS` entry: a target whose
#: nearest 1to1 candidate is farther than this, and that has more than one
#: candidate, adopts the one at the position of its catalog 2MASS designation
#: (within `TMASS_MATCH_RADIUS`), with ``match_type`` = '2mass', or nothing.
#: The epoch taken for the 2MASS positions (observed 1997-2001).
TMASS_EPOCH = 2000.0
#: arcsec; a candidate this close to the 2MASS position is the 2MASS source
TMASS_MATCH_RADIUS = 1.0
#: arcsec; a target with no single gaia_source source within this radius
#: passing the magnitude check, but with several whose combined G does, is
#: an unresolved blend and gets no 1to1 match (see `blended_targets`)
BLEND_RADIUS = 1.0
#: arcsec; with no magnitude to compare (no catalog magnitude or no G), a
#: source this close is adopted on separation alone. Targets whose catalog
#: position came from Gaia match to < 5 mas; microlensing hosts (blends,
#: never safe to adopt blind) all lie beyond ~13 mas.
MAX_SEP_NO_MAG = 0.01

#: G - V as a polynomial in BP - RP (Riello et al. 2021, A&A 649, A3,
#: Table C.2; valid for -0.5 < BP - RP < 5.0), lowest order first.
G_MINUS_V_COEFFS = [-0.02704, 0.01424, -0.2156, 0.01426]
G_MINUS_V_BP_RP_RANGE = (-0.5, 5.0)

#: all_source_astrometry.quality_flag bit 4: spurious candidate. Such
#: sources are never adopted by the all_source fallback match.
SPURIOUS_BIT = 0b10000

GAIA_COLUMNS = ['source_id', 'ra', 'dec', 'ref_epoch', 'pmra', 'pmdec',
                'parallax', 'ruwe', 'phot_g_mean_mag', 'phot_g_mean_flux',
                'bp_rp']

#: Columns of GAIA_COLUMNS that come from all_source_photometry.
PHOT_COLUMNS = ['phot_g_mean_mag', 'phot_g_mean_flux', 'bp_rp']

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

#: Performance Verification table of Gaia exoplanet candidates
#: (Performance_verification/GaiaExoplanetCandidates, a single whole-sky file).
#: It fills ``gaia_planet_status`` (see `gaia_planet_status`). Skipped if
#: absent.
EXOPLANET_CANDIDATES_TABLE = 'gaia_exoplanet_candidates'
EXOPLANET_CANDIDATES_COLUMNS = ['gaia_confirmed_id', 'known_system',
                                'comments']

#: ``comments`` values in gaia_exoplanet_candidates that mark a candidate as
#: not a planet.
GAIA_FALSE_POSITIVE_COMMENTS = ['REJECTED', 'SPURIOUS']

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
    'match_type': 'magsep (nearest source passing the separation and '
                  'magnitude checks), 2mass (several sources pass but all '
                  'lie beyond tmass_sep of the target; adopted because it is '
                  'at the position of the catalog 2MASS designation), sep '
                  '(no magnitude to compare; adopted because it '
                  'is within MAX_SEP_NO_MAG of the target) or manual (set by '
                  'hand for this host; see the manual_matches setting in '
                  'dr4_match.py)',
    'match_table': 'gaia_source, or all_source for a source not in '
                   'gaia_source (used only for targets with no gaia_source '
                   'match, e.g. stars DR4 left out of gaia_source as the '
                   'loser of a duplicate pair)',
    'contamination_1arcsec': 'Fraction of the G flux within 1 arcsec of '
                             'the target that is not from the matched '
                             'source',
    'contamination_4arcsec': 'Fraction of the G flux within 4 arcsec of '
                             'the target that is not from the matched '
                             'source',
    'contamination_20arcsec': 'Fraction of the G flux within 20 arcsec of '
                              'the target that is not from the matched '
                              'source',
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
    'gaia_planet_status': 'Planet status from the Gaia DR4 Performance '
                          'Verification gaia_exoplanet_candidates table: '
                          'confirmed, candidate, falsepositive or none. '
                          'Sources of planets already known (known_system) '
                          'are none, unless Gaia confirmed the planet '
                          '(gaia_confirmed_id)',
    'catalog_epoch': 'Epoch assumed for the catalog position when matching '
                     '(Julian years)',
    'dr3_match_type': 'How dr3_source_id was chosen from dr3_neighbourhood: '
                      'probable (nearest probable_match), same_id (no '
                      'probable match; the neighbour with the same source_id)'
                      ' or none',
    'nasa_planet_status': 'Best status among the target\'s planet signals '
                          'in the NASA Exoplanet Archive: confirmed, '
                          'candidate, falsepositive or none',
    'gaia_known_system': 'known_system of the source in '
                         'gaia_exoplanet_candidates, if any',
    'known_system_check': 'For sources with a gaia_known_system: agree if '
                          'nasa_planet_status is confirmed or candidate, '
                          'otherwise disagree; no_known_system if none',
}

#: ``nasa_planet_status`` and ``gaia_planet_status`` values, best first. A
#: star gets the best status among its planet signals (see `planet_status`
#: and `gaia_planet_status`).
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
        tbl['nasa_planet_status'] = _filled(tbl['nasa_planet_status'],
                                            'none', str)
    else:
        tbl['nasa_planet_status'] = 'confirmed'
    keep.append('nasa_planet_status')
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
        Columns ``kepid`` or ``epic_number``, and ``nasa_planet_status``, one row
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
    out = Table({id_col: ids, 'nasa_planet_status': status,
                 '_rank': np.array([PLANET_STATUS.index(x) for x in status])})
    out = out[ids > 0]
    out.sort([id_col, '_rank'])
    out = _first_per_group(out, id_col)
    out.remove_column('_rank')
    return out


# ---------------------------------------------------------------------------
# Steps 2-4: Gaia queries (archive ADQL or local files)
# ---------------------------------------------------------------------------

#: all_source_astrometry columns read for the all_source fallback match.
ALL_SOURCE_COLUMNS = ['source_id', 'ra', 'dec', 'ref_epoch', 'pmra', 'pmdec',
                      'parallax', 'ruwe', 'quality_flag', 'in_gaia_source']

#: Where each archive table lives under the local DR4 root
#: (``/mnt/ceph/users/gaia/dr4``). Tables not listed here are looked for as
#: ``<root>/<group>/<CamelCaseName>`` (see `gaia_local.LocalGaia`); run
#: ``dr4_match.py --list-tables`` to check what is found. Checked against the
#: DR4 mirror on 2026-12-02.
DR4_TABLE_PATHS = {
    'gaia_source': 'GaiaSource',
    'rvs_two_body_orbit': 'Spectroscopy/RvsTwoBodyOrbit',
    'vari_summary': 'Variability/VariSummary',
    'nss_two_body_orbit': 'Non-single_stars/NssTwoBodyOrbit',
    'nss_acceleration_astro': 'Non-single_stars/NssAccelerationAstro',
    'nss_multiple_orbits': 'Non-single_stars/NssMultipleOrbits',
    'nss_non_linear_spectro': 'Non-single_stars/NssNonLinearSpectro',
    'nss_vim_fl': 'Non-single_stars/NssVimFl',
    'nss_masses': 'Non-single_stars/NssMasses',
    'nss_multiplicity': 'Non-single_stars/NssMultiplicity',
    'nss_resolved_pair': 'Non-single_stars/NssResolvedPair',
    'dr3_neighbourhood': 'Cross_match/Dr3Neighbourhood',
    EXOPLANET_CANDIDATES_TABLE:
        'Performance_verification/GaiaExoplanetCandidates',
    'all_source_astrometry': 'All-source/AllSourceAstrometry',
    'all_source_photometry': 'All-source/AllSourcePhotometry',
    'all_source_flags': 'All-source/AllSourceFlags',
}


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


def ancillary_specs():
    """
    The ancillary-data lookups: archive table name -> columns (besides
    ``source_id``) needed to summarize it.
    """
    specs = {
        'all_source_flags': FLAG_COLUMNS + ['in_ap_' + n for n in AP_TABLES],
        'vari_summary': ['in_vari_' + n for n in VARI_TABLES
                         if n not in VARI_NOT_IN_SUMMARY],
        'rvs_two_body_orbit': [],
    }
    for name in VARI_NOT_IN_SUMMARY:
        specs['vari_' + name] = []
    for table in NSS_TABLES:
        if table in NSS_SOLUTION_TABLES:
            specs[table] = ['solution_type']
        elif table == 'nss_masses':
            specs[table] = ['combination_method',
                            'exoplanet_candidate_hrd_proba',
                            'lowmass_candidate_hrd_proba']
        else:
            specs[table] = []
    specs[EXOPLANET_CANDIDATES_TABLE] = EXOPLANET_CANDIDATES_COLUMNS
    return specs


def validation_specs(cfg):
    """
    The debug-table lookups: DR4's own match to DR3 and, for catalogs with a
    2MASS designation, to 2MASS. Archive table name -> columns.
    """
    specs = {'dr3_neighbourhood': ['dr3_source_id', 'angular_distance',
                                   'probable_match']}
    if cfg['tmass_col']:
        specs['tmass_psc_xsc_best_neighbour'] = ['original_ext_source_id']
    return specs


def ancillary_queries(schema):
    """ADQL for the ancillary-data lookups, keyed by archive table name."""
    return {t: lookup_query(schema, t, c)
            for t, c in ancillary_specs().items()}


def validation_queries(cfg, schema):
    """ADQL for the debug-table lookups, keyed by archive table name."""
    return {t: lookup_query(schema, t, c)
            for t, c in validation_specs(cfg).items()}


class ArchiveBackend:
    """
    Run the queries as ADQL jobs on the ESA Gaia archive.

    Parameters
    ----------
    schema : str
        Archive schema, e.g. ``'gaiadr4'``.
    chunk_size : int
        Targets per cone-search upload.
    """

    def __init__(self, schema='gaiadr4', chunk_size=25000):
        self.schema = schema
        self.chunk_size = chunk_size

    def _run(self, query, upload, name, chunk_size):
        from gaia_crossmatch import run_upload_query
        return run_upload_query(query, upload, upload_name=name,
                                chunk_size=chunk_size)

    def gaia_cone(self, cfg, upload):
        """``gaia_source`` cone search; see `gaia_source_query`."""
        return self._run(gaia_source_query(cfg, self.schema), upload,
                         'targets', self.chunk_size)

    def all_source_match_cone(self, cfg, upload):
        """Cone of all_source sources that are not in gaia_source, with
        the columns of the gaia_source cone plus ``quality_flag``."""
        cols = (['g.' + c for c in GAIA_COLUMNS if c not in PHOT_COLUMNS]
                + ['g.quality_flag', 'g.in_gaia_source']
                + ['p.' + c for c in PHOT_COLUMNS])
        join_phot = ('LEFT OUTER JOIN {0}.all_source_photometry AS p\n'
                     '  ON p.source_id = g.source_id').format(self.schema)
        query = cone_query(cfg, self.schema + '.all_source_astrometry', cols,
                           cfg['cone_radius'], extra_join=join_phot)
        cone = self._run(query, upload, 'targets', self.chunk_size)
        cone = cone[~_filled(cone['in_gaia_source'], False, bool)]
        return cone[GAIA_COLUMNS + ['quality_flag', cfg['id_col'], 'angdist']]

    def has_table(self, name):
        """Whether the archive serves ``schema.name``."""
        from astroquery.gaia import Gaia
        try:
            Gaia.load_table(self.schema + '.' + name, verbose=False)
        except Exception:
            return False
        return True

    def lookup(self, table, source_ids, columns=()):
        """Rows of ``table`` for ``source_ids``; None if there is no
        such table."""
        if not self.has_table(table):
            return None
        ids = Table({'source_id': np.unique(source_ids)})
        return self._run(lookup_query(self.schema, table, columns), ids,
                         'ids', 200000)


class LocalBackend:
    """
    Run the queries on a local copy of the release (see `gaia_local`).

    Parameters
    ----------
    root : str
        Release directory, e.g. ``/mnt/ceph/users/gaia/dr4``.
    table_paths : dict, optional
        Archive table name -> path under ``root``; default `DR4_TABLE_PATHS`.
    workers : int
        Files read in parallel.
    allow_missing_columns : bool
        Return columns a table lacks as null (with a warning) instead of
        raising `KeyError`.
    progress_every : int
        Log progress every this many targets (cone searches) or source ids
        (lookups), and at least once a minute.
    """

    def __init__(self, root, table_paths=None, workers=8,
                 allow_missing_columns=False, progress_every=1000):
        import gaia_local
        self.gl = gaia_local
        self.gaia = gaia_local.LocalGaia(
            root, DR4_TABLE_PATHS if table_paths is None else table_paths)
        self.workers = workers
        self.allow_missing_columns = allow_missing_columns
        self.progress_every = progress_every

    def table(self, name, required=True):
        """`gaia_local.GaiaTable` for ``name``."""
        tbl = self.gaia.table(name)
        if tbl is None and required:
            raise FileNotFoundError('table {0} not found under {1}'.format(
                name, self.gaia.root))
        return tbl

    def cone(self, cfg, upload, table, columns, radius):
        """
        Cone search with the same output columns as `cone_query`:
        ``columns``, the target id and ``angdist`` (deg).
        """
        tidx, matches = self.gl.cone_search(
            self.table(table), np.asarray(upload[cfg['ra_col']], float),
            np.asarray(upload[cfg['dec_col']], float), radius, columns,
            workers=self.workers, progress_every=self.progress_every)
        matches[cfg['id_col']] = np.asarray(upload[cfg['id_col']])[tidx]
        print('  {0} matches to {1} targets'.format(
            len(matches), len(np.unique(tidx))))
        return matches[list(columns) + [cfg['id_col'], 'angdist']]

    def gaia_cone(self, cfg, upload):
        """``gaia_source`` cone search, with the columns of
        `gaia_source_query`."""
        return self.cone(cfg, upload, 'gaia_source', GAIA_COLUMNS,
                         cfg['cone_radius'])

    def all_source_match_cone(self, cfg, upload):
        """
        Cone of the all_source sources that are not in gaia_source, within
        ``cfg['cone_radius']``, with the columns of `gaia_cone` plus
        ``quality_flag``. None if there are no all_source tables.
        """
        if self.table('all_source_astrometry', required=False) is None:
            return None
        cone = self._all_source(cfg, upload, cfg['cone_radius'],
                                ALL_SOURCE_COLUMNS, PHOT_COLUMNS)
        cone = cone[~_filled(cone['in_gaia_source'], False, bool)]
        return cone[GAIA_COLUMNS + ['quality_flag', cfg['id_col'], 'angdist']]

    def _all_source(self, cfg, upload, radius, astro_cols, phot_cols):
        """Cone search all_source_astrometry and left-join
        all_source_photometry ``phot_cols``."""
        print('  all_source cone, {0} arcsec'.format(radius))
        cone = self.cone(cfg, upload, 'all_source_astrometry', astro_cols,
                         radius)
        ids = np.asarray(cone['source_id'])
        phot = self.lookup('all_source_photometry', ids, phot_cols)
        if phot is None:
            raise FileNotFoundError('all_source_photometry not found')
        cone['_row'] = np.arange(len(cone))
        cone = join(cone, phot, keys='source_id', join_type='left')
        cone.sort('_row')
        cone.remove_column('_row')
        return cone

    def lookup(self, table, source_ids, columns=()):
        """Rows of ``table`` for ``source_ids``; None if there is no
        such table."""
        tbl = self.table(table, required=False)
        if tbl is None:
            return None
        return self.gl.lookup(tbl, source_ids, columns,
                              allow_missing=self.allow_missing_columns,
                              workers=self.workers,
                              progress_every=self.progress_every)


def run_lookups(specs, source_ids, backend):
    """
    Run the lookups in ``specs`` (archive table name -> columns) for
    ``source_ids``.

    Returns a dict of result tables keyed by archive table name. Tables that
    are not available are reported and returned as `None`.
    """
    source_ids = np.unique(source_ids)
    results = {}
    for table, columns in specs.items():
        print('[{0}] looking up {1} sources in {2} ...'.format(
            time.strftime('%H:%M:%S'), len(source_ids), table), flush=True)
        results[table] = backend.lookup(table, source_ids, columns)
        if results[table] is None:
            warnings.warn('{0} is not available; skipping'.format(table))
        else:
            print('  {0} rows'.format(len(results[table])))
    return results


def run_ancillary_queries(source_ids, backend):
    """`run_lookups` for `ancillary_specs`."""
    return run_lookups(ancillary_specs(), source_ids, backend)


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
    (the target's ``catalog_epoch`` if ``targets`` has that column, otherwise
    ``cfg['epoch']``) along its proper motion before computing the separation.
    Where ``pmra``/``pmdec`` are null, ``pmra_all_source``/``pmdec_all_source``
    are used if present (see `add_all_source_pm`).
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
    if 'pmra_all_source' in tbl.colnames:     # see `add_all_source_pm`
        missing = ~(np.isfinite(pmra) & np.isfinite(pmdec))
        pmra = np.where(missing, _filled(tbl['pmra_all_source']), pmra)
        pmdec = np.where(missing, _filled(tbl['pmdec_all_source']), pmdec)
    has_pm = np.isfinite(pmra) & np.isfinite(pmdec)
    epoch = (_filled(tbl['catalog_epoch']) if 'catalog_epoch' in tbl.colnames
             else cfg['epoch'])
    dt = epoch - _filled(tbl['ref_epoch'])            # yr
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


def unmatched_targets(gaia_cone, targets, cfg, include_contested=False):
    """
    Ids of the targets with no 1to1 match (`select_one_to_one`).

    Targets dropped as contested are left out unless ``include_contested``:
    they have a match that another host claims too, so a wider search (the
    fallback epochs, the all_source match) must not give them a new one.
    """
    best = select_one_to_one(match_separations(gaia_cone, targets, cfg), cfg,
                             manual=False)
    ids = np.asarray(targets[cfg['id_col']])
    matched = np.asarray(best[cfg['id_col']])
    if not include_contested:
        matched = np.concatenate([matched, best.meta['contested_ids']])
    return ids[~np.isin(ids, matched)]


def assign_epochs(gaia_cone, targets, cfg):
    """
    ``targets`` with a ``catalog_epoch`` column: ``cfg['epoch']``, or for
    targets with no 1to1 match at that epoch, the first of
    ``cfg['fallback_epochs']`` at which they have one (not counting a match
    contested by another host). Targets dropped as contested at
    ``cfg['epoch']`` keep it. Hosts with a manual match that gives an epoch
    get that epoch.
    """
    targets = targets.copy()
    targets['catalog_epoch'] = np.full(len(targets), cfg['epoch'])
    manual_epoch = np.array(
        [manual_match(cfg, h)[1] or np.nan
         for h in np.asarray(targets[cfg['host_col']]).astype(str)], float)
    has_manual = np.isfinite(manual_epoch)
    if not cfg.get('fallback_epochs'):
        targets['catalog_epoch'][has_manual] = manual_epoch[has_manual]
        return targets
    ids = np.asarray(targets[cfg['id_col']])
    todo = np.isin(ids, unmatched_targets(gaia_cone, targets, cfg))
    for epoch in cfg['fallback_epochs']:
        trial = targets.copy()
        trial['catalog_epoch'][todo] = epoch
        # a target contested at this epoch is not counted as matched by it
        newly = todo & ~np.isin(ids, unmatched_targets(
            gaia_cone, trial, cfg, include_contested=True))
        targets['catalog_epoch'][newly] = epoch
        todo &= ~newly
        print('{0} targets matched with their position taken as J{1}'.format(
            int(newly.sum()), epoch))
    targets['catalog_epoch'][has_manual] = manual_epoch[has_manual]
    return targets


def fallback_cfg(cfg):
    """``cfg`` with the cone radius of the fallback-epoch cone search."""
    return dict(cfg, cone_radius=cfg['fallback_cone_radius'])


def count_within(ids, sep, radius):
    """For each row, the number of rows with the same id within ``radius``."""
    _, inverse = np.unique(np.asarray(ids), return_inverse=True)
    counts = np.bincount(inverse, weights=np.asarray(sep) <= radius)
    return counts[inverse].astype(np.int16)


def allowed_mag_diff(matches, cfg):
    """
    The range of ``mag_diff`` (G - catalog magnitude) accepted by
    `select_one_to_one`.

    Normally +-`MAX_MAG_DIFF`. For a V-band catalog (``cfg['mag_band'] ==
    'V'``), red stars are much brighter in G than in V, so the lower limit
    is moved down by the G - V expected from the source's BP - RP
    (`G_MINUS_V_COEFFS`, with BP - RP clipped to its valid range) when that
    is negative. The window is never narrowed; sources without BP - RP get
    the normal window.

    Returns
    -------
    lo, hi : `~numpy.ndarray`
    """
    n = len(matches)
    lo = np.full(n, -MAX_MAG_DIFF)
    hi = np.full(n, MAX_MAG_DIFF)
    lo += np.minimum(expected_mag_diff(matches, cfg), 0.)
    return lo, hi


def expected_mag_diff(matches, cfg):
    """
    Expected ``mag_diff`` (G - catalog magnitude) of a correct match: G - V
    from BP - RP (`G_MINUS_V_COEFFS`, BP - RP clipped to its valid range) for
    a V-band catalog, and 0 otherwise or without BP - RP.
    """
    expected = np.zeros(len(matches))
    if cfg.get('mag_band') == 'V' and 'bp_rp' in matches.colnames:
        bp_rp = np.clip(_filled(matches['bp_rp']), *G_MINUS_V_BP_RP_RANGE)
        g_minus_v = np.polynomial.polynomial.polyval(bp_rp, G_MINUS_V_COEFFS)
        expected = np.nan_to_num(g_minus_v, nan=0.)
    return expected


def manual_match(cfg, host):
    """(source_id, epoch) of ``host``'s manual match; (-1, None) if none."""
    value = (cfg.get('manual_matches') or {}).get(host, -1)
    return tuple(value) if isinstance(value, (tuple, list)) else (value, None)


def manual_rows(matches, cfg):
    """Rows of ``matches`` that are a manual match
    (``cfg['manual_matches']``)."""
    hosts = np.asarray(matches[cfg['host_col']]).astype(str)
    want = np.array([manual_match(cfg, h)[0] for h in hosts], dtype=np.int64)
    return want == np.asarray(matches['source_id'], dtype=np.int64)


def tmass_position(designations):
    """
    (ra, dec) in degrees encoded in 2MASS designations
    (``'2MASS Jhhmmssss+ddmmsss'``); NaN where there is none.
    """
    ids = _tmass_id(designations)
    ra = np.full(len(ids), np.nan)
    dec = np.full(len(ids), np.nan)
    for i, v in enumerate(ids.tolist()):
        if len(v) != 16 or v[8] not in '+-' or not (v[:8] + v[9:]).isdigit():
            continue
        ra[i] = 15 * (int(v[0:2]) + int(v[2:4]) / 60.
                      + int(v[4:8]) / 100. / 3600.)
        dec[i] = (int(v[9:11]) + int(v[11:13]) / 60.
                  + int(v[13:16]) / 10. / 3600.) * (-1 if v[8] == '-' else 1)
    return ra, dec


def tmass_separation(matches, cfg, release=RELEASE):
    """
    Separation (arcsec) of each row's Gaia source, moved to `TMASS_EPOCH`
    with its proper motion, from the position of the target's 2MASS
    designation; NaN without one.
    """
    ra0, dec0 = tmass_position(matches[cfg['tmass_col']])
    dt = TMASS_EPOCH - release['epoch']
    dec = _filled(matches['dec'])
    cosd = np.cos(np.radians(dec))
    ra = _filled(matches['ra']) + np.nan_to_num(
        _filled(matches['pmra'])) * dt / 3.6e6 / cosd
    dec = dec + np.nan_to_num(_filled(matches['pmdec'])) * dt / 3.6e6
    r1, d1, r0, d0 = map(np.radians, (ra, dec, ra0, dec0))
    hav = (np.sin((d1 - d0) / 2) ** 2
           + np.cos(d1) * np.cos(d0) * np.sin((r1 - r0) / 2) ** 2)
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(hav, 0, 1)))) * 3600


def blended_targets(matches, cfg, radius=None):
    """
    Ids of the targets that are unresolved blends: within ``radius``
    (default `BLEND_RADIUS`) of the target no source (gaia_source or
    all_source) has a G that passes the magnitude check of
    `select_one_to_one`, but at least two gaia_source sources have a combined
    G that does (checked against the window of the brightest of them).
    all_source sources are left out of the sum because they can be the
    duplicate of a gaia_source one.
    """
    radius = BLEND_RADIUS if radius is None else radius
    id_col = cfg['id_col']
    ids = np.asarray(matches[id_col])
    near = np.asarray(matches['ang_dist']) <= radius
    dmag = _filled(matches['mag_diff'])
    lo, hi = allowed_mag_diff(matches, cfg)
    single_ok = near & (dmag >= lo) & (dmag <= hi)          # NaN fails
    gmag = _filled(matches['phot_g_mean_mag'])
    use = near & np.isfinite(gmag) & np.isfinite(dmag)
    if 'match_table' in matches.colnames:
        use &= np.asarray(matches['match_table']).astype(str) == 'gaia_source'
    use &= ~np.isin(ids, ids[single_ok])
    if not use.any():
        return ids[:0]
    sub_ids, gmag, dmag = ids[use], gmag[use], dmag[use]
    lo, hi = lo[use], hi[use]
    uids, group = np.unique(sub_ids, return_inverse=True)
    n = np.bincount(group, minlength=len(uids))
    combined = -2.5 * np.log10(np.bincount(group, weights=10 ** (-0.4 * gmag),
                                           minlength=len(uids)))
    # brightest source of each target: its catalog magnitude (G - mag_diff,
    # the same for every row of a target) and magnitude window
    order = np.lexsort((gmag, group))
    first = order[np.r_[True, group[order][1:] != group[order][:-1]]]
    comb_dmag = combined - (gmag - dmag)[first]
    comb_ok = (comb_dmag >= lo[first]) & (comb_dmag <= hi[first])
    return uids[(n >= 2) & comb_ok]


def select_one_to_one(matches, cfg, manual=True):
    """
    Adopt one Gaia source per target.

    The adopted source is the nearest one within ``cfg['match_radius']`` whose
    G magnitude agrees with the catalog magnitude (to within `MAX_MAG_DIFF`,
    or the colour-dependent window of `allowed_mag_diff` for V). Sources no
    more than `TIE_SEP` farther than the nearest count as equally near; of
    those, the one whose ``mag_diff`` is closest to `expected_mag_diff` is
    adopted.
    Targets that are unresolved blends (`blended_targets`) get no match.
    If ``cfg['tmass_sep']`` is set and every such source of a target is
    farther than that, a single source is adopted as usual, but of several
    only the one at the position of the target's 2MASS designation (within
    `TMASS_MATCH_RADIUS`) is adopted, with ``match_type`` = '2mass'; with
    none there (or no designation) the target gets no match.
    Targets with no such source may instead adopt the nearest source with no
    ``mag_diff`` (no catalog magnitude or no G) if it is within
    `MAX_SEP_NO_MAG`, with ``match_type`` = 'sep'.
    If several hosts (``cfg['host_col']``) adopt the same Gaia source, the
    source is contested and none of those hosts gets a match (a host does not
    fall back to its next candidate). A manual match counts as a claim on its
    source, but is itself always kept.

    Hosts in ``cfg['manual_matches']`` instead get the source listed there
    (if it is in ``matches``, at any separation), with ``match_type`` =
    'manual'; set ``manual=False`` to ignore them (used while deciding
    which targets need wider searches). Everything else has
    ``match_type`` = 'magsep' (or 'sep', above).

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
        One row per matched target. ``meta['contested_ids']`` holds the ids
        of the targets dropped as contested.

    Only gaia_source sources are considered: all_source sources that are not
    in gaia_source (``match_table`` = 'all_source', see
    `add_all_source_matches`) appear in the radius tables but are never
    adopted. Nearly all of them are the losers of DR4 duplicate pairs, whose
    astrometry is poor (median RUWE ~6 for Kepler).
    """
    if 'match_table' in matches.colnames:
        matches = matches[np.asarray(matches['match_table']).astype(str)
                          == 'gaia_source']
    sep = np.asarray(matches['ang_dist'])
    dmag = _filled(matches['mag_diff'])
    lo, hi = allowed_mag_diff(matches, cfg)
    in_radius = sep <= cfg['match_radius']
    mag_ok = in_radius & (dmag >= lo) & (dmag <= hi)     # NaN fails
    # separation-only fallback, just for targets with no magnitude-checked
    # match (a G-less duplicate must not beat a magnitude-checked source)
    ids = np.asarray(matches[cfg['id_col']])
    has_mag_ok = np.isin(ids, ids[mag_ok])
    sep_only = (np.isnan(dmag) & (sep <= MAX_SEP_NO_MAG) & in_radius
                & ~has_mag_ok)
    ok = mag_ok | sep_only
    # unresolved blends: no one source is the target
    blends = blended_targets(matches, cfg)
    if len(blends):
        ok &= ~np.isin(ids, blends)
        print('{0} targets are unresolved blends within {1:g} arcsec; no '
              '1to1 match: {2}'.format(len(blends), BLEND_RADIUS, ', '.join(
                  str(b) for b in blends[:10])
              + (', ...' if len(blends) > 10 else '')))

    best = matches[ok]
    best.sort([cfg['id_col'], 'ang_dist'])
    # near-ties in separation are decided by the magnitude agreement
    ids = np.asarray(best[cfg['id_col']])
    first = np.r_[True, ids[1:] != ids[:-1]] if len(best) else np.zeros(0, bool)
    group = np.cumsum(first) - 1
    best_sep = np.asarray(best['ang_dist'])
    nearest = best_sep[first][group]
    mag_off = np.abs(_filled(best['mag_diff']) - expected_mag_diff(best, cfg))
    best['_tied'] = best_sep - nearest <= TIE_SEP
    best['_mag_off'] = np.where(best['_tied'], np.nan_to_num(mag_off, nan=np.inf),
                                np.inf)
    # beyond tmass_sep, several candidates are decided by 2MASS
    best['_tmass'] = np.zeros(len(best), bool)
    if cfg.get('tmass_sep') is not None and len(best):
        n_cand = np.bincount(group)[group]
        far = (nearest > cfg['tmass_sep']) & (n_cand > 1)
        tsep = np.full(len(best), np.nan)
        tsep[far] = tmass_separation(best[far], cfg)
        on_tmass = far & (tsep <= TMASS_MATCH_RADIUS)      # NaN fails
        best['_tmass'] = on_tmass
        # adopt the candidate nearest the 2MASS position; drop the rest
        best['_mag_off'] = np.where(far, np.where(on_tmass, tsep, np.inf),
                                    best['_mag_off'])
        keep_group = np.bincount(group, weights=on_tmass,
                                 minlength=group.max() + 1) > 0
        n_far = len(np.unique(group[far]))
        n_kept = int(np.sum(keep_group[np.unique(group[far])]))
        if n_far:
            print('{0} targets with several candidates beyond {1:g} arcsec: '
                  '{2} matched by 2MASS position, {3} left unmatched'.format(
                      n_far, cfg['tmass_sep'], n_kept, n_far - n_kept))
        best = best[~far | keep_group[group]]
    best.sort([cfg['id_col'], '_mag_off', 'ang_dist'])
    best = _first_per_group(best, cfg['id_col'])
    best.remove_columns(['_tied', '_mag_off'])

    best['match_type'] = np.where(
        best['_tmass'], '2mass',
        np.where(np.isnan(_filled(best['mag_diff'])), 'sep', 'magsep')
    ).astype('U6')
    best.remove_column('_tmass')

    is_manual = manual_rows(matches, cfg) if manual else np.zeros(
        len(matches), bool)
    forced = None
    if is_manual.any():
        forced = _first_per_group(matches[is_manual], cfg['id_col'])
        forced['match_type'] = np.full(len(forced), 'manual', dtype='U6')
        ids = np.asarray(forced[cfg['id_col']])
        best = best[~np.isin(np.asarray(best[cfg['id_col']]), ids)]

    # a Gaia source adopted by more than one host is contested and dropped
    # for all of them; a manual match counts as a claim but is always kept
    claims = [best] + ([forced] if forced is not None else [])
    sid = np.concatenate([np.asarray(t['source_id']) for t in claims])
    host = np.concatenate([np.asarray(t[cfg['host_col']]).astype(str)
                           for t in claims])
    pair = np.char.add(np.char.add(sid.astype(str), ' '), host)
    _, first_pair = np.unique(pair, return_index=True)  # distinct (source, host)
    sids, n_hosts = np.unique(sid[first_pair], return_counts=True)
    contested = np.isin(np.asarray(best['source_id']), sids[n_hosts > 1])
    if contested.any():
        print('{0} targets dropped from the 1to1 match because another host '
              'adopted the same Gaia source: {1}'.format(
                  int(contested.sum()), ', '.join(
                      str(t) for t in best[cfg['id_col']][contested][:10])
                  + (', ...' if contested.sum() > 10 else '')))
    contested_ids = np.unique(np.asarray(best[cfg['id_col']])[contested])
    best = best[~contested]
    if forced is not None:
        best = vstack([best, forced[best.colnames]],
                      metadata_conflicts='silent')

    best.sort(cfg['id_col'])
    best.meta['contested_ids'] = contested_ids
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

    # Gaia exoplanet candidates; the columns are left out entirely when the
    # table was not available
    cand = results.get(EXOPLANET_CANDIDATES_TABLE)
    if cand is not None:
        status, known = gaia_planet_status(source_ids, cand)
        anc['gaia_planet_status'] = status
        anc['gaia_known_system'] = known
    return anc


def gaia_planet_status(source_ids, cand):
    """
    Planet status of each source from the gaia_exoplanet_candidates table.

    Each row of the table gets a status:

    * ``confirmed``: ``gaia_confirmed_id`` is set (this has the final say,
      whatever ``comments`` holds, e.g. Gaia-3);
    * ``falsepositive``: ``comments`` is one of `GAIA_FALSE_POSITIVE_COMMENTS`;
    * ``candidate``: anything else.

    A source gets the best (`PLANET_STATUS`) status among its rows, except
    that a source with a ``known_system`` in any row gets ``none``: the
    column is reserved for planets found in the Gaia data. Planets Gaia
    confirmed (``gaia_confirmed_id``) stay ``confirmed`` even with a
    ``known_system`` (e.g. Gaia-4, Gaia-6).

    Parameters
    ----------
    source_ids : array-like
        Sorted unique source ids.
    cand : `~astropy.table.Table`
        Rows of gaia_exoplanet_candidates with ``source_id`` and
        `EXOPLANET_CANDIDATES_COLUMNS`.

    Returns
    -------
    status : `~numpy.ndarray` of str
    known_system : `~numpy.ndarray` of str
        The source's ``known_system`` ('' if none).
    """
    source_ids = np.asarray(source_ids)
    sid = np.asarray(cand['source_id'])
    confirmed = np.char.strip(_filled(cand['gaia_confirmed_id'], '', str)) != ''
    comments = np.char.upper(np.char.strip(_filled(cand['comments'], '', str)))
    known = np.char.strip(_filled(cand['known_system'], '', str))
    row_status = np.where(confirmed, 'confirmed', np.where(
        np.isin(comments, GAIA_FALSE_POSITIVE_COMMENTS), 'falsepositive',
        'candidate'))
    rank = np.array([PLANET_STATUS.index(x) for x in row_status], dtype=int)

    best = np.full(len(source_ids), PLANET_STATUS.index('none'))
    known_of = np.full(len(source_ids), '', dtype=object)
    rows = np.searchsorted(source_ids, sid)
    ok = (rows < len(source_ids)) & (source_ids[np.clip(rows, 0, len(source_ids) - 1)] == sid)
    np.minimum.at(best, rows[ok], rank[ok])
    for r, k in zip(rows[ok], known[ok]):
        if k and not known_of[r]:
            known_of[r] = k
    has_known = known_of != ''
    best[has_known & (best != PLANET_STATUS.index('confirmed'))] = \
        PLANET_STATUS.index('none')
    status = np.array(PLANET_STATUS)[best]
    width = max([len(k) for k in known_of] + [1])
    return status, known_of.astype('U{0}'.format(width))


def output_columns(cfg, one_to_one=False):
    """
    Ordered output column names for a radius table or the 1to1 table.

    The 1to1 order is the one documented in ``datamodel/<catalog>_dr4_1to1.txt``:
    target, Gaia DR4, match information, contamination, ancillary.
    """
    cols = ([cfg['id_col']] + cfg['other_id_cols']
            + [cfg['ra_col'], cfg['dec_col'], cfg['mag_col'],
               'nasa_planet_status']
            + (['catalog_epoch'] if cfg.get('fallback_epochs') else [])
            + ['source_id', 'ra', 'dec', 'pmra', 'pmdec', 'parallax', 'ruwe',
               'phot_g_mean_mag', 'bp_rp']
            + ([] if one_to_one else ['match_table'])
            + ['match_type', 'ang_dist', 'pm_corrected',
               'mag_diff', 'n_gaia_1arcsec', 'n_gaia_4arcsec'])
    if one_to_one:
        cols += ['contamination_{0:g}arcsec'.format(r) for r in CONTAM_RADII]
    else:
        cols += ['in_1to1']
    cols += (['non_single_star', 'nss_tables', 'nss_solution_types',
              'exoplanet_candidate_hrd_proba', 'lowmass_candidate_hrd_proba',
              'has_rvs_orbit']
             + [c for c in FLAG_COLUMNS if c != 'non_single_star']
             + ['ap_tables', 'has_vari', 'vari_tables',
                'gaia_planet_status'])
    return cols


def _finalize(tbl, cfg, catalog, columns, release=RELEASE):
    """Select and order ``columns``, and attach units and descriptions.

    Columns missing from ``tbl`` are skipped (e.g. gaia_planet_status when
    the gaia_exoplanet_candidates table was not available).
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
    tbl.meta = {'CATALOG': catalog, 'GAIA_DR': release['name'],
                'CAT_EPOC': cfg['epoch'], 'GAIA_EPO': release['epoch']}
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
    debug = best[[id_col, 'source_id', 'match_type', 'ang_dist', 'mag_diff']
                 + ['contamination_{0:g}arcsec'.format(r)
                    for r in CONTAM_RADII]]
    sid = np.asarray(debug['source_id'])

    # DR3 ids to check against: NASA's, and the previous pipeline's
    references = {}
    if 'gaia_dr3_id_nasa' in best.colnames:
        references['nasa'] = _gaia_id(best['gaia_dr3_id_nasa'])
    if previous is not None:
        prev = dict(zip(np.asarray(previous[id_col]).tolist(),
                        np.asarray(previous['source_id']).tolist()))
        references['previous'] = np.array(
            [prev.get(t, -1) for t in np.asarray(debug[id_col]).tolist()],
            dtype=np.int64)

    # DR4 -> DR3: the nearest probable match or, failing that (bright stars
    # often have none), the neighbour that kept the same source_id, or, if
    # dr3_neighbourhood has neither, the DR4 source_id itself when it equals
    # a reference DR3 id (the source kept its id)
    dr3 = validation.get('dr3_neighbourhood')
    if dr3 is None:
        print('note: no dr3_neighbourhood; skipping the DR3 checks')
    else:
        dr3 = dr3.copy()
        dr3.sort(['source_id', 'angular_distance'])
        probable = _first_per_group(
            dr3[_filled(dr3['probable_match'], False, bool)], 'source_id')
        same = _first_per_group(
            dr3[np.asarray(dr3['dr3_source_id']) == np.asarray(dr3['source_id'])],
            'source_id')
        p_id = _lookup(sid, probable, 'dr3_source_id', -1)
        s_id = _lookup(sid, same, 'dr3_source_id', -1)
        use_p = p_id != -1
        unchanged = (~use_p & (s_id == -1)
                     & np.any([sid == ref for ref in references.values()]
                              + [np.zeros(len(sid), bool)], axis=0))
        debug['dr3_source_id'] = np.where(
            use_p, p_id, np.where(unchanged, sid, s_id)).astype(np.int64)
        debug['dr3_ang_dist'] = np.where(
            use_p, _lookup(sid, probable, 'angular_distance', np.nan),
            _lookup(sid, same, 'angular_distance', np.nan))
        debug['dr3_match_type'] = np.where(
            use_p, 'probable', np.where(
                s_id != -1, 'same_id',
                np.where(unchanged, 'unchanged_id', 'none'))).astype('U12')
        values, counts = np.unique(debug['dr3_match_type'], return_counts=True)
        print('dr3_match_type: {0}'.format(', '.join(
            '{0} {1}'.format(n, v) for v, n in zip(values, counts))))

    if dr3 is not None and 'gaia_dr3_id_nasa' in best.colnames:
        debug['gaia_dr3_id_nasa'] = best['gaia_dr3_id_nasa']
        debug['dr3_check_nasa'] = compare_ids(
            debug['dr3_source_id'], references['nasa'], -1)

    if dr3 is not None and previous is not None:
        debug['dr3_source_id_previous'] = references['previous']
        debug['dr3_check_previous'] = compare_ids(
            debug['dr3_source_id'], debug['dr3_source_id_previous'], -1)

    tmass = validation.get('tmass_psc_xsc_best_neighbour')
    if cfg['tmass_col'] and tmass is None:
        print('note: no tmass_psc_xsc_best_neighbour; skipping the 2MASS '
              'check')
    elif cfg['tmass_col']:
        debug[cfg['tmass_col']] = best[cfg['tmass_col']]
        debug['tmass_dr4'] = _tmass_id(
            _lookup(sid, tmass, 'original_ext_source_id', ''))
        debug['tmass_check'] = compare_ids(
            debug['tmass_dr4'], _tmass_id(best[cfg['tmass_col']]), '')

    # Gaia candidates of known systems should be known planet hosts
    if 'gaia_known_system' in best.colnames and \
            'nasa_planet_status' in best.colnames:
        known = np.asarray(best['gaia_known_system']).astype(str)
        nasa = np.asarray(best['nasa_planet_status']).astype(str)
        debug['nasa_planet_status'] = nasa
        debug['gaia_known_system'] = known
        debug['known_system_check'] = np.where(
            known == '', 'no_known_system',
            np.where(np.isin(nasa, ['confirmed', 'candidate']), 'agree',
                     'disagree')).astype('U15')
        bad = debug[debug['known_system_check'] == 'disagree']
        if len(bad):
            warnings.warn('{0} matched sources have a Gaia known_system but '
                          'no NASA confirmed/candidate planet: {1}'.format(
                              len(bad), ', '.join(
                                  '{0} ({1})'.format(t, k) for t, k in zip(
                                      bad[id_col][:10],
                                      bad['gaia_known_system'][:10]))))
    else:
        print('note: no gaia_known_system; skipping the known_system check')

    for col in debug.colnames:
        if col.endswith('_check') or '_check_' in col:
            values, counts = np.unique(debug[col], return_counts=True)
            print('{0}: {1}'.format(col, ', '.join(
                '{0} {1}'.format(n, v) for v, n in zip(values, counts))))
    return debug


def make_products(catalog, targets, gaia_cone, ancillary,
                  validation, previous=None, release=RELEASE):
    """
    Build the radius tables and the 1to1 table.

    Parameters
    ----------
    catalog : str
        Key of `CATALOGS`.
    targets : `~astropy.table.Table`
        Output of `load_targets`.
    gaia_cone : `~astropy.table.Table`
        Result of the ``gaia`` step.
    ancillary : `~astropy.table.Table`
        Output of `summarize_ancillary`.
    validation : dict
        Results of `validation_queries`, keyed by archive table name.
    previous : `~astropy.table.Table`, optional
        The previous (DR3) pipeline 1to1 table, for the debug table.
    release : dict
        Release settings recorded in the headers; see `RELEASE`.

    Returns
    -------
    products : dict
        Output tables keyed by file suffix (``'20arcsec'``, ..., ``'1to1'``,
        ``'debug'``).
    """
    cfg = CATALOGS[catalog]
    id_col = cfg['id_col']

    targets = assign_epochs(gaia_cone, targets, cfg)
    if 'match_table' not in gaia_cone.colnames:
        gaia_cone = gaia_cone.copy()
        gaia_cone['match_table'] = np.full(len(gaia_cone), 'gaia_source')
    cone = match_separations(gaia_cone, targets, cfg)
    in_gs = np.asarray(cone['match_table']).astype(str) == 'gaia_source'
    # counts are of gaia_source sources only
    sep = np.asarray(cone['ang_dist'])
    gs_sep = np.where(in_gs, sep, np.inf)
    cone['n_gaia_1arcsec'] = count_within(cone[id_col], gs_sep, 1.)
    cone['n_gaia_4arcsec'] = count_within(cone[id_col], gs_sep, 4.)

    # manual matches can be farther than the largest radius
    matches = join(cone[(sep <= max(cfg['radii'])) | manual_rows(cone, cfg)],
                   ancillary,
                   keys='source_id', join_type='left')
    matches.sort([id_col, 'ang_dist'])

    best = select_one_to_one(matches, cfg)

    # contamination from the gaia_source neighbours, in apertures centred on
    # the target's catalog position (as a light curve's aperture is)
    max_r = max(CONTAM_RADII)
    near = cone[sep <= max_r]
    near_gs = in_gs[sep <= max_r]
    matched_of = dict(zip(np.asarray(best[id_col]).tolist(),
                          np.asarray(best['source_id']).tolist()))
    is_match = np.array([matched_of.get(t) == sid for t, sid in zip(
        np.asarray(near[id_col]).tolist(),
        np.asarray(near['source_id']).tolist())], dtype=bool)
    neighbours = near[near_gs | is_match]
    # from G magnitudes: a few sources have phot_g_mean_mag but no flux
    flux = 10 ** (-0.4 * _filled(neighbours['phot_g_mean_mag']))
    for radius in CONTAM_RADII:
        best['contamination_{0:g}arcsec'.format(radius)] = contamination(
            neighbours, best, id_col, flux, radius=radius)

    adopted = set(zip(np.asarray(best[id_col]).tolist(),
                      np.asarray(best['source_id']).tolist()))
    matches['in_1to1'] = [pair in adopted for pair in
                          zip(np.asarray(matches[id_col]).tolist(),
                              np.asarray(matches['source_id']).tolist())]

    products = {}
    for r in cfg['radii']:
        sub = matches[np.asarray(matches['ang_dist']) <= r]
        products['{0:g}arcsec'.format(r)] = _finalize(
            sub, cfg, catalog, output_columns(cfg), release)
    products['1to1'] = _finalize(best, cfg, catalog,
                                 output_columns(cfg, one_to_one=True), release)
    debug = make_debug(best, cfg, validation, previous)
    products['debug'] = _finalize(debug, cfg, catalog, debug.colnames,
                                  release)
    return products


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

STEPS = ['targets', 'gaia', 'ancillary', 'validation', 'combine']

DEFAULT_DATA_DIR = '/mnt/ceph/users/mbedell/gaia-kepler'
DEFAULT_GAIA_ROOT = '/mnt/ceph/users/gaia/dr4'


def tables_used(cfg):
    """Every archive table the pipeline reads for a catalog."""
    return (['gaia_source', 'all_source_astrometry', 'all_source_photometry']
            + list(ancillary_specs()) + list(validation_specs(cfg)))


def _subset(upload, ids, cfg):
    """Rows of ``upload`` whose target id is in ``ids``."""
    return upload[np.isin(np.asarray(upload[cfg['id_col']]), ids)]


def _replace_targets(cone, extra, ids, cfg):
    """``cone`` with the rows of targets ``ids`` replaced by ``extra``."""
    keep = ~np.isin(np.asarray(cone[cfg['id_col']]), ids)
    return vstack([cone[keep], extra[cone.colnames]],
                  metadata_conflicts='silent')


def add_all_source_pm(cone, backend, targets, cfg):
    """
    ``cone`` with ``pmra_all_source`` and ``pmdec_all_source``: the
    all_source_astrometry proper motion of the sources whose gaia_source
    proper motion is null (null otherwise). Only sources whose G magnitude
    passes their target's magnitude check (`allowed_mag_diff`) are looked
    up, since only those can be adopted.

    gaia_source leaves the proper motion null when a source's astrometry
    comes from e.g. a non-single-star acceleration solution, as for several
    bright nearby hosts; `match_separations` uses these columns to move such
    sources to the catalog epoch. The published ``pmra``/``pmdec`` are not
    changed.
    """
    cone = cone.copy()
    n = len(cone)
    missing = ~(np.isfinite(_filled(cone['pmra']))
                & np.isfinite(_filled(cone['pmdec'])))
    mag_of = dict(zip(np.asarray(targets[cfg['id_col']]).tolist(),
                      _filled(targets[cfg['mag_col']]).tolist()))
    mag_diff = (_filled(cone['phot_g_mean_mag'])
                - np.array([mag_of.get(t, np.nan)
                            for t in np.asarray(cone[cfg['id_col']]).tolist()]))
    lo, hi = allowed_mag_diff(cone, cfg)
    missing &= (mag_diff >= lo) & (mag_diff <= hi)
    pm = {'pmra': np.full(n, np.nan), 'pmdec': np.full(n, np.nan)}
    ids = np.unique(np.asarray(cone['source_id'])[missing])
    found = (backend.lookup('all_source_astrometry', ids, ['pmra', 'pmdec'])
             if len(ids) else None)
    if found is not None and len(found):
        for col in pm:
            values = dict(zip(np.asarray(found['source_id']).tolist(),
                              _filled(found[col]).tolist()))
            pm[col] = np.array([values.get(sid, np.nan) if m else np.nan
                                for sid, m in zip(
                                    np.asarray(cone['source_id']).tolist(),
                                    missing)])
    for col, values in pm.items():
        cone[col + '_all_source'] = np.ma.masked_invalid(values)
    print('  all_source proper motion for {0} of {1} candidate sources with '
          'none in gaia_source'.format(
              len(np.unique(np.asarray(cone['source_id'])[
                  np.isfinite(pm['pmra'])])), len(ids)))
    return cone


def add_all_source_matches(cone, targets, cfg, backend, upload):
    """
    ``cone`` (the gaia_source cone) with a ``match_table`` column, plus the
    all_source sources not in gaia_source around every target that still
    has no match (at any of its epochs; see `assign_epochs`). Targets dropped
    as contested are not searched.

    Spurious candidates (`SPURIOUS_BIT`) are left out. These sources (stars
    DR4 left out of gaia_source, mostly duplicate-pair losers) are listed in
    the radius tables only; `select_one_to_one` never adopts them.
    """
    cone = cone.copy()
    cone['match_table'] = np.full(len(cone), 'gaia_source', dtype='U11')
    missing = unmatched_targets(cone, assign_epochs(cone, targets, cfg), cfg)
    if not len(missing):
        return cone
    print('all_source cone search around {0} targets with no gaia_source '
          'match ...'.format(len(missing)))
    extra = backend.all_source_match_cone(cfg, _subset(upload, missing, cfg))
    if extra is None:
        print('note: no all_source tables; skipping the all_source match')
        return cone
    quality = _filled(extra['quality_flag'], 0, np.int64)
    extra = extra[(quality & SPURIOUS_BIT) == 0]
    extra['match_table'] = np.full(len(extra), 'all_source', dtype='U11')
    for col in ('pmra', 'pmdec'):
        extra[col + '_all_source'] = np.ma.masked_all(len(extra))
    print('  {0} all_source rows added'.format(len(extra)))
    return vstack([cone, extra[cone.colnames]], metadata_conflicts='silent')


def _write(tbl, path):
    """
    Write ``tbl`` to ``path`` via a temporary file, so that an interrupted
    job (e.g. preempted) never leaves a partial file that ``--skip-existing``
    would reuse.
    """
    root, ext = os.path.splitext(path)
    tmp = '{0}.tmp{1}{2}'.format(root, os.getpid(), ext)
    tbl.write(tmp, overwrite=True)
    os.replace(tmp, path)


def _read_table(path):
    """Read a table, with byte-string columns (as FITS gives) as str."""
    tbl = Table.read(path)
    tbl.convert_bytestring_to_unicode()
    return tbl


def run(catalog, backend, steps=STEPS, data_dir=DEFAULT_DATA_DIR,
        skip_existing=False, release=RELEASE, max_hosts=None):
    """
    Run the requested ``steps`` for ``catalog``; see the module docstring.

    Parameters
    ----------
    catalog : str
        Key of `CATALOGS`.
    backend : `LocalBackend` or `ArchiveBackend`
        Where the Gaia queries run.
    steps : list of str
        Subset of `STEPS`.
    data_dir : str
        Directory for intermediate files and products.
    skip_existing : bool
        Reuse intermediate files already on disk.
    release : dict
        Release settings; ``release['tag']`` names the files
        (``<catalog>_<tag>_*``).
    max_hosts : int, optional
        Keep only the targets of the first ``max_hosts`` hosts (for tests).
        Applied when the targets step runs.

    Returns
    -------
    dict
        Wall-clock seconds spent in each step that ran.
    """
    timings = {}
    clock = [time.time()]

    def done(step):
        now = time.time()
        timings[step] = now - clock[0]
        clock[0] = now
        print('[{0}: {1:.1f} s]'.format(step, timings[step]), flush=True)
    cfg = CATALOGS[catalog]

    def path(name):
        return os.path.join(data_dir, '{0}_{1}_{2}'.format(
            catalog, release['tag'], name))

    files = dict(targets=path('targets.ecsv'),
                 gaia=path('gaia_source_cone.fits'),
                 ancillary=path('ancillary.fits'),
                 validation=path('dr3_neighbourhood.fits'),
                 fallback=path('fallback_targets.ecsv'))
    validation_files = {t: path(t + '.fits') for t in validation_specs(cfg)}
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
        targets = load_targets(catalog)
        if max_hosts:
            hosts = np.asarray(targets[cfg['host_col']])
            _, first = np.unique(hosts, return_index=True)
            keep_hosts = hosts[np.sort(first)[:max_hosts]]
            targets = targets[np.isin(hosts, keep_hosts)]
        _write(targets, files['targets'])
        done('targets')

    targets = _read_table(files['targets'])
    upload = targets[[cfg['id_col'], cfg['ra_col'], cfg['dec_col']]]

    if todo('gaia'):
        print('cone search of gaia_source around {0} targets ...'.format(
            len(upload)))
        cone = add_all_source_pm(backend.gaia_cone(cfg, upload), backend,
                                 targets, cfg)
        if cfg.get('fallback_epochs'):
            missing = unmatched_targets(cone, targets, cfg)
            _write(Table({cfg['id_col']: missing}), files['fallback'])
            if len(missing):
                print('wider ({0} arcsec) cone search around {1} targets with '
                      'no match ...'.format(cfg['fallback_cone_radius'],
                                            len(missing)))
                cone = _replace_targets(cone, add_all_source_pm(
                    backend.gaia_cone(fallback_cfg(cfg),
                                      _subset(upload, missing, cfg)),
                    backend, targets, cfg), missing, cfg)
        cone = add_all_source_matches(cone, targets, cfg, backend, upload)
        _write(cone, files['gaia'])
        done('gaia')

    if todo('ancillary'):
        gaia = _read_table(files['gaia'])
        matches = match_separations(gaia, assign_epochs(gaia, targets, cfg),
                                    cfg)
        near = ((np.asarray(matches['ang_dist']) <= max(cfg['radii']))
                | manual_rows(matches, cfg))
        source_ids = np.unique(np.asarray(matches['source_id'][near]))
        results = run_ancillary_queries(source_ids, backend)
        _write(summarize_ancillary(source_ids, results), files['ancillary'])
        done('ancillary')

    if todo('validation'):
        gaia = _read_table(files['gaia'])
        matches = match_separations(gaia, assign_epochs(gaia, targets, cfg),
                                    cfg)
        ids = np.unique(np.asarray(
            select_one_to_one(matches, cfg)['source_id']))
        results = run_lookups(validation_specs(cfg), ids, backend)
        for table, result in results.items():
            if result is not None:
                _write(result, validation_files[table])
        done('validation')

    if 'combine' in steps:
        validation = {t: _read_table(f) for t, f in validation_files.items()
                      if os.path.exists(f)}
        previous = None
        if os.path.exists(previous_file):
            previous = _read_table(previous_file)
            previous = previous[[cfg['id_col'], 'source_id']]
        else:
            print('note: {0} not found; skipping the comparison with the '
                  'previous DR3 cross-match'.format(previous_file))
        products = make_products(catalog, targets, _read_table(files['gaia']),
                                 _read_table(files['ancillary']),
                                 validation, previous, release)
        for suffix, tbl in products.items():
            out = path(suffix + '.fits')
            _write(tbl, out)
            print('{0} rows, {1} targets -> {2}'.format(
                len(tbl), len(np.unique(np.asarray(tbl[cfg['id_col']]))), out))
        done('combine')

    print('timings: ' + ', '.join('{0} {1:.1f} s'.format(k, v)
                                  for k, v in timings.items()))
    return timings


def print_queries(catalog, schema='gaiadr4'):
    """Print every ADQL query the archive backend would run for ``catalog``."""
    cfg = CATALOGS[catalog]
    queries = {'gaia_source cone': gaia_source_query(cfg, schema)}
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
    ap.add_argument('--data-dir', default=DEFAULT_DATA_DIR)
    ap.add_argument('--skip-existing', action='store_true',
                    help='reuse intermediate files already on disk')
    ap.add_argument('--first-hosts', type=int, metavar='N',
                    help='only the targets of the first N hosts, for tests '
                         '(applied when the targets step runs)')
    ap.add_argument('--backend', choices=['local', 'archive'],
                    default='local',
                    help='read the local Gaia files (default) or query the '
                         'ESA archive')

    loc = ap.add_argument_group('local backend')
    loc.add_argument('--gaia-root', default=DEFAULT_GAIA_ROOT,
                     help='local release directory (default: %(default)s)')
    loc.add_argument('--workers', type=int, default=8,
                     help='files read in parallel (default: 8)')
    loc.add_argument('--progress-every', type=int, default=1000,
                     help='log progress every N targets or source ids, and '
                          'at least once a minute (default: 1000)')
    loc.add_argument('--list-tables', action='store_true',
                     help='print where each table was found and exit')

    arc = ap.add_argument_group('archive backend')
    arc.add_argument('--schema', default='gaiadr4',
                     help='Gaia archive schema (default: gaiadr4)')
    arc.add_argument('--chunk-size', type=int, default=25000,
                     help='targets per cone-search upload (default: 25000)')
    arc.add_argument('--login', action='store_true',
                     help='log in to the Gaia archive (recommended for '
                          'kepler/k2)')
    arc.add_argument('--user')
    arc.add_argument('--credentials-file')
    arc.add_argument('--dry-run', action='store_true',
                     help='print the ADQL queries and exit')
    args = ap.parse_args()

    if args.dry_run:
        print_queries(args.catalog, args.schema)
        return
    if args.backend == 'local':
        backend = LocalBackend(args.gaia_root, workers=args.workers,
                               progress_every=args.progress_every)
        if args.list_tables:
            backend.gaia.describe(tables_used(CATALOGS[args.catalog]))
            return
    else:
        if args.login:
            from gaia_crossmatch import login_to_gaia
            login_to_gaia(user=args.user,
                          credentials_file=args.credentials_file)
        backend = ArchiveBackend(args.schema, args.chunk_size)
    run(args.catalog, backend, steps=args.steps, data_dir=args.data_dir,
        skip_existing=args.skip_existing, max_hosts=args.first_hosts)


if __name__ == '__main__':
    main()
