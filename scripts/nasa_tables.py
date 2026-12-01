import urllib.parse

import numpy as np
from astropy.utils.data import download_file
from astropy.io import ascii
from astropy.table import QTable, Table
from astropy import units as u
from units import kepler_unit_map


# Current NASA Exoplanet Archive TAP endpoint. The legacy
# ``nph-nstedAPI?table=...`` services (get_table() above) are deprecated, so the
# Kepler-stellar / K2 / confirmed-planet loaders below all query TAP instead.
TAP_URL = 'https://exoplanetarchive.ipac.caltech.edu/TAP/sync'

# TAP table names for the legacy nstedAPI tables the pipeline used to hit:
#   q1_q17_dr25_ks  DR25 Kepler stellar (was table=q1_q17_dr25_stellar)
#   k2targets       K2 targets          (was table=k2targets)
#   k2pandc         K2 planets and candidates, one row per parameter set
#                   (replaces the retired ``k2candidates``; disposition lives in
#                   ``disposition`` and the host EPIC in ``epic_hostname``).
KEPLERSTELLAR_TABLE = 'q1_q17_dr25_ks'
KOIS_TABLE = 'q1_q17_dr25_koi'
K2TARGETS_TABLE = 'k2targets'
K2CANDIDATES_TABLE = 'k2pandc'


def get_tap_table(table_name, select=None, where=None, cache=True,
                  show_progress=True, table_path=None, format='csv'):
    """
    Download (and optionally cache) a table from the NASA Exoplanet Archive TAP
    service via a simple ADQL ``select`` query, and attach units where known.

    Parameters
    ----------
    table_name : str
        ADQL table to query (e.g. ``q1_q17_dr25_ks``).
    select : str (optional)
        Comma-separated column list. ``None`` selects all columns (``*``).
    where : str (optional)
        ADQL predicate appended as ``WHERE <where>``.
    cache, show_progress, table_path, format :
        As in get_table(); ``table_path`` reads a local file instead of querying.
    """
    if table_path is None:
        cols = select if select else '*'
        query = 'select {0} from {1}'.format(cols, table_name)
        if where:
            query += ' where {0}'.format(where)
        url = '{0}?query={1}&format={2}'.format(
            TAP_URL, urllib.parse.quote(query), format)
        table_path = download_file(url, cache=cache,
                                   show_progress=show_progress, timeout=600)
    table = Table.read(table_path, format='ascii.csv')

    for col in table.colnames:
        if col in kepler_unit_map:
            if not isinstance(kepler_unit_map[col], u.UnrecognizedUnit):
                table[col].unit = kepler_unit_map[col]
    return table

# Curated subset of pscomppars columns. The pscomppars schema differs from the
# retired ``exoplanets`` table, so these are the current equivalents of the
# planet/stellar parameters the pipeline used to request.
PSCOMPPARS_COLUMNS = (
    'pl_name,hostname,pl_letter,discoverymethod,pl_controv_flag,sy_pnum,ra,dec,'
    'pl_orbper,pl_orbpererr1,pl_orbpererr2,pl_orbsmax,pl_orbeccen,pl_orbincl,'
    'pl_bmassj,pl_bmassjerr1,pl_bmassjerr2,pl_bmassprov,pl_radj,pl_radjerr1,'
    'pl_radjerr2,pl_rade,pl_dens,ttv_flag,tran_flag,rv_flag,ima_flag,ast_flag,'
    'sy_dist,sy_disterr1,sy_disterr2,sy_gaiamag,sy_kepmag,sy_vmag,'
    'st_teff,st_tefferr1,st_tefferr2,st_mass,st_masserr1,st_masserr2,'
    'st_rad,st_raderr1,st_raderr2,st_logg,st_met,st_spectype,'
    'hd_name,hip_name,gaia_dr2_id,gaia_dr3_id,st_radv,disc_facility,disc_year'
)


def get_confirmed_planets_table_current(cache_path=None, columns=PSCOMPPARS_COLUMNS):
    """
    Load the NASA Exoplanet Archive confirmed planets from the current TAP
    ``pscomppars`` table (the retired ``exoplanets`` table that
    get_confirmed_planets_table() targets no longer exists).

    A ``pl_name`` column is rebuilt in the same lowercase, whitespace-stripped
    ``<hostname><letter>`` convention used by the historical cross-match inputs
    so the result joins directly against the Gaia cross-match FITS. The RA/Dec
    columns are renamed to ``ra_nasa``/``dec_nasa`` (the pipeline convention) so
    they carry their NASA provenance and never collide with the Gaia source
    ``ra``/``dec`` on join; they double as the coordinate list uploaded to the
    Gaia archive in step 2.

    Parameters
    ----------
    cache_path : str (optional)
        If given and the file exists, read it instead of querying the archive.
        If given and the file does not exist, the freshly downloaded table is
        written there for reuse.
    columns : str
        Comma-separated pscomppars columns to request.
    """
    import os
    import urllib.parse
    import urllib.request

    if cache_path is not None and os.path.exists(cache_path):
        table = Table.read(cache_path)
    else:
        query = 'select {0} from pscomppars'.format(columns)
        url = TAP_URL + '?query=' + urllib.parse.quote(query) + '&format=csv'
        local_path = download_file(url, cache=False, show_progress=True,
                                   timeout=180)
        table = Table.read(local_path, format='csv')

        # Rebuild the historical lowercase pl_name = <hostname><letter>.
        table['pl_name'] = [str(h).lower().replace(' ', '') + str(l).strip()
                            for h, l in zip(table['hostname'], table['pl_letter'])]

        if cache_path is not None:
            table.write(cache_path, overwrite=True)

    # Rename RA/Dec to the pipeline convention (also handles an older cache that
    # still carries the bare ra/dec column names).
    for old, new in (('ra', 'ra_nasa'), ('dec', 'dec_nasa')):
        if old in table.colnames:
            table.rename_column(old, new)

    return table

def get_kois_table(cache=True, show_progress=True,
                            table_path=None, select=None, format='csv'):
    """
    Download (and optionally cache) the DR25 Kepler Objects of Interest table
    from the NASA Exoplanet Archive TAP service (``q1_q17_dr25_koi``; the legacy
    ``nph-nstedAPI?table=q1_q17_dr25_koi`` endpoint is deprecated).

    One row per KOI (a star may host several), with the archive disposition in
    ``koi_disposition`` (CANDIDATE / CONFIRMED / FALSE POSITIVE) keyed on ``kepid``.

    Column descriptions: `here
    <https://exoplanetarchive.ipac.caltech.edu/docs/API_kepcandidate_columns.html>`_
    """
    return get_tap_table(KOIS_TABLE, select=select, cache=cache,
                         show_progress=show_progress, table_path=table_path,
                         format=format)
    
def get_keplerstellar_table(cache=True, show_progress=True,
                                table_path=None, select=None, format='csv'):
    """
    Download (and optionally cache) the DR25 Kepler Stellar table from the NASA
    Exoplanet Archive TAP service (``q1_q17_dr25_ks``; the legacy
    ``nph-nstedAPI?table=q1_q17_dr25_stellar`` endpoint is deprecated).

    Column descriptions: `here
    <https://exoplanetarchive.ipac.caltech.edu/docs/API_keplerstellar_columns.html>`_
    """
    return get_tap_table(KEPLERSTELLAR_TABLE, select=select, cache=cache,
                         show_progress=show_progress, table_path=table_path,
                         format=format)

def get_k2targets_table(cache=True, show_progress=True,
                                table_path=None, select=None, format='csv'):
    """
    Download (and optionally cache) the K2 Targets table from the NASA Exoplanet
    Archive TAP service (``k2targets``; the legacy ``nph-nstedAPI?table=k2targets``
    endpoint is deprecated).

    Column descriptions: `here
    <https://exoplanetarchive.ipac.caltech.edu/docs/API_k2_columns.html>`_
    """
    return get_tap_table(K2TARGETS_TABLE, select=select, cache=cache,
                         show_progress=show_progress, table_path=table_path,
                         format=format)

def get_k2candidates_table(cache=True, show_progress=True,
                                table_path=None, select=None, format='csv'):
    """
    Download (and optionally cache) the K2 planets-and-candidates table from the
    NASA Exoplanet Archive TAP service (``k2pandc``; replaces the retired
    ``k2candidates`` table).

    Note the schema differs from the old ``k2candidates``: the disposition is in
    ``disposition`` (not ``k2c_disp``), the host EPIC in ``epic_hostname`` (a
    string like ``"EPIC 211390903"``, not the numeric ``epic_number``), and
    there is one row per parameter set -- ``default_flag == 1`` marks the adopted
    one. There is no ``k2c_note`` equivalent (only ``pl_nnotes``, a count). The
    default ``select`` pulls just the columns the pipeline needs.

    Column descriptions: `here
    <https://exoplanetarchive.ipac.caltech.edu/docs/API_k2pandc_columns.html>`_
    """
    if select is None:
        select = ('epic_hostname,epic_candname,pl_name,disposition,'
                  'disp_refname,default_flag,pl_nnotes')
    return get_tap_table(K2CANDIDATES_TABLE, select=select, cache=cache,
                         show_progress=show_progress, table_path=table_path,
                         format=format)
