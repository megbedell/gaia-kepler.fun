"""
Automated Gaia archive cone cross-match.

This replaces HOWTO.md step 2 -- the by-hand "upload a CSV to the online Gaia
archive and run an ADQL query" step -- with an `astroquery.gaia` TAP job. A
table of target coordinates is uploaded to the ESA Gaia archive and matched
against `gaiadr3.gaia_source_lite` inside a cone of the given radius (default
30 arcsec), returning every Gaia source within the radius of each target
together with the angular separation `angdist` (in DEGREES, matching the
convention `build_tables_w_dist.py` expects).

The ADQL issued is the astroquery equivalent of the HOWTO query:

    SELECT gaia.*, tbl.<id>, tbl.<ra>, tbl.<dec>,
      DISTANCE(tbl.<ra>, tbl.<dec>, gaia.ra, gaia.dec) AS angdist
    FROM tap_upload.<name> AS tbl
    JOIN gaiadr3.gaia_source_lite AS gaia
      ON 1=CONTAINS(POINT(tbl.<ra>, tbl.<dec>),
                    CIRCLE(gaia.ra, gaia.dec, <radius>/3600.0))

Anonymous uploads work for modest target lists (e.g. the ~4k confirmed-planet
hosts). For the full Kepler (~200k) or K2 target lists, log in to your (free)
Gaia archive account with `--login` so the larger upload/result quotas apply.

Command line
------------
    python gaia_crossmatch.py --catalog exoplanets
    python gaia_crossmatch.py --catalog kepler --login
    python gaia_crossmatch.py --coord-file mine.csv --ra-col ra --dec-col dec \
        --id-col name --out ../data/mine-dr3-30arcsec.fits

From Python
-----------
    from gaia_crossmatch import gaia_cone_crossmatch
    tbl = gaia_cone_crossmatch('confirmed_coords.csv', 'ra_nasa', 'dec_nasa',
                               id_col='pl_name',
                               out_file='../data/exoplanets-dr3-30arcsec.fits')
"""

import argparse
import http.client
import os
import ssl
import tempfile
import time

import numpy as np
from astropy.table import Table, vstack
from astroquery.gaia import Gaia

# Transient network failures seen against the ESA Gaia archive on the large
# uploads/downloads; these are retried per chunk rather than aborting the run.
_TRANSIENT_NET_ERRORS = (http.client.IncompleteRead, ssl.SSLError,
                         ConnectionError, TimeoutError, OSError)


def _backoff(attempt):
    """Seconds to wait before retry `attempt` (capped exponential backoff)."""
    return min(60, 5 * 2 ** (attempt - 1))


def _fix_varlength_strings(tbl):
    """
    Coerce object / variable-length string columns to fixed-length strings so a
    vstacked, in-memory result can be written to FITS. gaia_source_lite carries
    variable-length char columns that astropy's FITS writer rejects ("Illegal
    format P..A()"); the single-job path sidesteps this by letting the archive
    serialise the FITS, but the chunked path assembles the table locally.
    """
    for name in tbl.colnames:
        col = tbl[name]
        if col.dtype.kind == 'O':
            vals = ['' if v is None else str(v) for v in col]
            width = max((len(v) for v in vals), default=1)
            tbl[name] = np.array(vals, dtype='U{0}'.format(max(width, 1)))
    return tbl

# Coordinate files produced by make_coord_files.py / query.py, with the column
# names each one carries and the output path build_tables_w_dist.py looks for.
CATALOGS = {
    'kepler': dict(coord_file='kic_lc_coords.csv', ra_col='ra_kic',
                   dec_col='dec_kic', id_col='kepid',
                   out_file='../data/kepler-dr3-30arcsec.fits'),
    'k2': dict(coord_file='epic_coords.csv', ra_col='ra_epic',
               dec_col='dec_epic', id_col='epic_number',
               out_file='../data/k2-dr3-30arcsec.fits'),
    'exoplanets': dict(coord_file='confirmed_coords.csv', ra_col='ra_nasa',
                       dec_col='dec_nasa', id_col='pl_name',
                       out_file='../data/exoplanets-dr3-30arcsec.fits'),
}


def login_to_gaia(user=None, password=None, credentials_file=None):
    """
    Authenticate to the ESA Gaia archive. Any of the standard astroquery
    login styles work: pass `user`/`password`, a `credentials_file`, or leave
    all None to be prompted interactively.
    """
    if credentials_file is not None:
        Gaia.login(credentials_file=credentials_file)
    elif user is not None:
        Gaia.login(user=user, password=password)
    else:
        Gaia.login()


def _run_upload_job(query, upload_tbl, upload_name, max_retries=6,
                    verbose=True):
    """
    Upload one table and return the query result, retrying on transient
    network failures. The ESA archive connection drops downloads/uploads
    intermittently for large jobs (IncompleteRead, SSLEOFError), so each job is
    retried with backoff before giving up.
    """
    last_err = None
    for attempt in range(1, max_retries + 1):
        tmp = tempfile.NamedTemporaryFile(suffix='.xml', delete=False)
        tmp.close()
        try:
            upload_tbl.write(tmp.name, format='votable', overwrite=True)
            job = Gaia.launch_job_async(query, upload_resource=tmp.name,
                                        upload_table_name=upload_name,
                                        verbose=False)
            return job.get_results()
        except _TRANSIENT_NET_ERRORS as e:
            last_err = e
            if verbose:
                print('    attempt {0}/{1} failed ({2}); retrying in {3}s ...'
                      .format(attempt, max_retries, type(e).__name__,
                              _backoff(attempt)))
            time.sleep(_backoff(attempt))
        finally:
            os.remove(tmp.name)
    raise last_err


def run_upload_query(query, upload_tbl, upload_name='xmatch_upload',
                     chunk_size=None, verbose=True):
    """
    Run an ADQL query that joins against an uploaded table.

    The upload is referenced in the query as ``tap_upload.<upload_name>``. If
    ``chunk_size`` is set and the upload is longer, it is split into batches
    of that many rows, one archive job is run per batch, and the results are
    stacked. Each job is retried on transient network failures.

    Parameters
    ----------
    query : str
        ADQL query referencing ``tap_upload.<upload_name>``.
    upload_tbl : `~astropy.table.Table`
        Table to upload.
    upload_name : str
        Name of the uploaded table in the query.
    chunk_size : int, optional
        Maximum number of uploaded rows per archive job.
    verbose : bool
        Print progress.

    Returns
    -------
    `~astropy.table.Table`
        The stacked query results, with variable-length string columns
        converted to fixed width so the table can be written to FITS.
    """
    n = len(upload_tbl)
    step = chunk_size if chunk_size else max(n, 1)
    n_chunks = max(1, (n + step - 1) // step)
    pieces = []
    for i in range(n_chunks):
        chunk = upload_tbl[i * step:(i + 1) * step]
        if verbose and n_chunks > 1:
            print('  chunk {0}/{1}: {2} rows ...'.format(i + 1, n_chunks,
                                                       len(chunk)))
        pieces.append(_run_upload_job(query, chunk, upload_name,
                                      verbose=verbose))
    result = vstack(pieces, metadata_conflicts='silent')
    return _fix_varlength_strings(result)


def _read_coords(coord_file, ra_col, dec_col, id_col=None):
    """Load the coordinate CSV, tidy stray whitespace, keep only what we send."""
    tbl = Table.read(coord_file, format='ascii.csv')
    # coordinate CSVs written with `f.write('a, b, c\n')` carry padded headers
    for c in list(tbl.colnames):
        if c != c.strip():
            tbl.rename_column(c, c.strip())
    keep = [c for c in (id_col, ra_col, dec_col) if c is not None]
    missing = [c for c in keep if c not in tbl.colnames]
    if missing:
        raise KeyError('{0} not found in {1}; columns are {2}'.format(
            missing, coord_file, tbl.colnames))
    return tbl[keep]


def gaia_cone_crossmatch(coord_file, ra_col, dec_col, id_col=None,
                         out_file=None, radius_arcsec=30.0,
                         gaia_table='gaiadr3.gaia_source_lite',
                         upload_name='xmatch_upload', login=False,
                         user=None, password=None, credentials_file=None,
                         chunk_size=None, verbose=True):
    """
    Run a cone cross-match of an uploaded coordinate list against the Gaia
    archive and (optionally) write the result to a FITS file.

    Parameters
    ----------
    coord_file : str
        CSV of target coordinates (one row per target).
    ra_col, dec_col : str
        Names of the RA/Dec columns in `coord_file` (ICRS degrees).
    id_col : str, optional
        Target identifier column to carry through (e.g. 'kepid', 'pl_name').
    out_file : str, optional
        If given, write the matched table here as FITS.
    radius_arcsec : float
        Cone search radius in arcseconds (default 30).
    gaia_table : str
        Gaia source table to match against.
    upload_name : str
        Name for the uploaded temporary table (tap_upload.<upload_name>).
    login : bool
        Authenticate first (recommended for the large Kepler/K2 lists).
    user, password, credentials_file :
        Passed to `login_to_gaia` when `login` is True.
    chunk_size : int, optional
        If set and there are more than `chunk_size` targets, split the upload
        into batches of this many targets, run one cone job per batch, and
        vstack the results. This keeps any single upload/download modest, which
        is much more robust for the very large lists (the full K2 job in one
        shot overruns the connection with SSL/IncompleteRead errors). ``None``
        (default) runs a single job and lets the archive serialise the FITS.

    Returns
    -------
    `astropy.table.Table`
        Every Gaia source within `radius_arcsec` of a target, with `angdist`
        (degrees) and the carried-through target columns.
    """
    if login:
        login_to_gaia(user=user, password=password,
                      credentials_file=credentials_file)

    targets = _read_coords(coord_file, ra_col, dec_col, id_col)
    if verbose:
        print('uploading {0} targets from {1}'.format(len(targets), coord_file))

    sel_cols = 'gaia.*'
    for c in (id_col, ra_col, dec_col):
        if c is not None:
            sel_cols += ', tbl.{0}'.format(c)

    query = (
        "SELECT {cols},\n"
        "  DISTANCE(tbl.{ra}, tbl.{dec}, gaia.ra, gaia.dec) AS angdist\n"
        "FROM tap_upload.{up} AS tbl\n"
        "JOIN {gaia} AS gaia\n"
        "  ON 1=CONTAINS(POINT(tbl.{ra}, tbl.{dec}),\n"
        "                CIRCLE(gaia.ra, gaia.dec, {rad}/3600.0))"
    ).format(cols=sel_cols, ra=ra_col, dec=dec_col, up=upload_name,
             gaia=gaia_table, rad=float(radius_arcsec))

    if chunk_size and len(targets) > chunk_size:
        if verbose:
            print('running {0}-arcsec cone match against {1} ...'
                  .format(radius_arcsec, gaia_table))
        result = run_upload_query(query, targets, upload_name=upload_name,
                                  chunk_size=chunk_size, verbose=verbose)
        if out_file is not None:
            result.write(out_file, format='fits', overwrite=True)
    else:
        # single job: let the archive return FITS directly. gaia_source_lite
        # carries variable-length string columns that astropy's own FITS writer
        # rejects ("Illegal format P13A()"), whereas the server serialises them
        # cleanly -- and this matches how the tables were originally downloaded.
        tmp = tempfile.NamedTemporaryFile(suffix='.xml', delete=False)
        tmp.close()
        try:
            targets.write(tmp.name, format='votable', overwrite=True)
            if verbose:
                print('running {0}-arcsec cone match against {1} ...'.format(
                    radius_arcsec, gaia_table))
            job = Gaia.launch_job_async(
                query, upload_resource=tmp.name, upload_table_name=upload_name,
                output_file=out_file, output_format='fits',
                dump_to_file=out_file is not None, verbose=verbose)
            result = job.get_results()
        finally:
            os.remove(tmp.name)

    if verbose:
        n_targets = len(set(result[id_col])) if id_col in result.colnames else '?'
        print('{0} Gaia sources matched to {1} distinct targets'.format(
            len(result), n_targets))
        if out_file is not None:
            print('wrote {0}'.format(out_file))
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--catalog', choices=sorted(CATALOGS),
                    help='use the preset coord file / columns / output path')
    ap.add_argument('--coord-file', help='CSV of target coordinates')
    ap.add_argument('--ra-col')
    ap.add_argument('--dec-col')
    ap.add_argument('--id-col')
    ap.add_argument('--out', help='output FITS path')
    ap.add_argument('--radius', type=float, default=30.0,
                    help='cone radius in arcsec (default 30)')
    ap.add_argument('--gaia-table', default='gaiadr3.gaia_source_lite')
    ap.add_argument('--login', action='store_true',
                    help='log in to the Gaia archive (recommended for kepler/k2)')
    ap.add_argument('--user')
    ap.add_argument('--credentials-file')
    args = ap.parse_args()

    if args.catalog:
        cfg = dict(CATALOGS[args.catalog])
        if args.coord_file:
            cfg['coord_file'] = args.coord_file
        if args.ra_col:
            cfg['ra_col'] = args.ra_col
        if args.dec_col:
            cfg['dec_col'] = args.dec_col
        if args.id_col:
            cfg['id_col'] = args.id_col
        if args.out:
            cfg['out_file'] = args.out
    else:
        if not (args.coord_file and args.ra_col and args.dec_col):
            ap.error('provide --catalog, or --coord-file with --ra-col/--dec-col')
        cfg = dict(coord_file=args.coord_file, ra_col=args.ra_col,
                   dec_col=args.dec_col, id_col=args.id_col, out_file=args.out)

    gaia_cone_crossmatch(radius_arcsec=args.radius, gaia_table=args.gaia_table,
                         login=args.login, user=args.user,
                         credentials_file=args.credentials_file, **cfg)


if __name__ == '__main__':
    main()
