"""
Automated Bailer-Jones distance cross-match for Gaia DR3.

This replaces HOWTO.md step 3 -- the by-hand "trim to source_ids in TOPCAT,
connect to ARI-Gaia, join to gaiadr2_complements.geometric_distance" step,
which the HOWTO notes was never done for DR3.

For (E)DR3 the Bailer-Jones et al. (2021) geometric & photogeometric distances
live in the ESA Gaia archive itself, in table `external.gaiaedr3_distance`, so a
single `astroquery.gaia` TAP job does the whole thing. (EDR3 and DR3 share
identical `source_id`s, so these are the DR3 distances.) We upload the unique
Gaia source_ids from a cone-match result and join:

    SELECT bj.* FROM tap_upload.<name> AS t
    JOIN external.gaiaedr3_distance AS bj ON t.source_id = bj.source_id

Uploads are chunked, so the same code scales from the ~11k exoplanet-host
sources to the ~1.3M Kepler cone sources. Log in with `--login` for the large
Kepler/K2 lists to get the bigger upload/result quotas.

Output columns (native EDR3 Bailer-Jones schema, distances in parsecs):
    source_id,
    r_med_geo, r_lo_geo, r_hi_geo,                 (geometric)
    r_med_photogeo, r_lo_photogeo, r_hi_photogeo,  (photogeometric)
    flag

Note: this schema differs from the DR2 ARI-Gaia table the current
`build_tables_w_dist.clean_dist_table` expects (r_est/r_lo/r_hi/r_len/
result_flag/modality_flag). The rough DR3 equivalents are r_med_geo -> r_est,
r_lo_geo -> r_lo, r_hi_geo -> r_hi; there is no direct counterpart for
r_len/result_flag/modality_flag (EDR3 collapses quality info into `flag`), so
that helper needs a small update before the distances are folded back in.

Command line
------------
    python bailerjones_crossmatch.py --in ../data/exoplanets-dr3-30arcsec.fits \
        --out ../data/exoplanets_30arcsec_dist.fits
    python bailerjones_crossmatch.py --in ../data/kepler-dr3-30arcsec.fits \
        --out ../data/kepler_30arcsec_dist.fits --login

From Python
-----------
    from bailerjones_crossmatch import bailerjones_crossmatch
    dist = bailerjones_crossmatch('../data/exoplanets-dr3-30arcsec.fits',
                                  '../data/exoplanets_30arcsec_dist.fits')
"""

import argparse
import os
import tempfile

import numpy as np
from astropy.table import Table, vstack
from astroquery.gaia import Gaia


def login_to_gaia(user=None, password=None, credentials_file=None):
    """Authenticate to the ESA Gaia archive (see gaia_crossmatch.login_to_gaia)."""
    if credentials_file is not None:
        Gaia.login(credentials_file=credentials_file)
    elif user is not None:
        Gaia.login(user=user, password=password)
    else:
        Gaia.login()


def _fix_varlength_strings(tbl):
    """
    Coerce object / variable-length string columns to fixed-length strings so
    the table can be written to FITS. The Bailer-Jones `flag` column comes back
    as a variable-length char array (e.g. '10033'), which astropy's FITS writer
    rejects ("Illegal format P5A()").
    """
    for name in tbl.colnames:
        col = tbl[name]
        if col.dtype.kind == 'O':
            tbl[name] = np.array(
                ['' if v is None else str(v) for v in col], dtype='U32')
    return tbl


def _unique_source_ids(source_input, source_id_col='source_id'):
    """
    Return the unique, valid Gaia source_ids from a FITS/table path, an astropy
    table, or an array-like of ids.
    """
    if isinstance(source_input, str):
        tbl = Table.read(source_input)
        ids = np.asarray(tbl[source_id_col])
    elif isinstance(source_input, Table):
        ids = np.asarray(source_input[source_id_col])
    else:
        ids = np.asarray(source_input)
    ids = ids[np.isfinite(ids.astype(float))].astype(np.int64)
    return np.unique(ids)


def bailerjones_crossmatch(source_input, out_file=None, chunk_size=100000,
                           distance_table='external.gaiaedr3_distance',
                           source_id_col='source_id', upload_name='bj_upload',
                           login=False, user=None, password=None,
                           credentials_file=None, verbose=True):
    """
    Join a set of Gaia source_ids to the Bailer-Jones (2021) (E)DR3 distances.

    Parameters
    ----------
    source_input : str | Table | array-like
        A cone-match FITS/table containing a `source_id` column, an astropy
        Table, or an array of source_ids.
    out_file : str, optional
        If given, write the distance table here as FITS.
    chunk_size : int
        Number of source_ids uploaded per TAP job (keeps single uploads sane
        for large catalogs; lower it if you hit upload limits).
    distance_table : str
        Archive table holding the Bailer-Jones distances.
    login : bool
        Authenticate first (recommended for the large Kepler/K2 lists).

    Returns
    -------
    `astropy.table.Table`
        source_id + Bailer-Jones geometric/photogeometric distances (parsecs).
    """
    if login:
        login_to_gaia(user=user, password=password,
                      credentials_file=credentials_file)

    ids = _unique_source_ids(source_input, source_id_col=source_id_col)
    if verbose:
        print('{0} unique source_ids to match'.format(len(ids)))

    query = (
        "SELECT bj.* FROM tap_upload.{up} AS t\n"
        "JOIN {dist} AS bj ON t.source_id = bj.source_id"
    ).format(up=upload_name, dist=distance_table)

    pieces = []
    n_chunks = int(np.ceil(len(ids) / chunk_size)) if len(ids) else 0
    for i in range(n_chunks):
        chunk = ids[i * chunk_size:(i + 1) * chunk_size]
        up = Table({'source_id': chunk})
        tmp = tempfile.NamedTemporaryFile(suffix='.xml', delete=False)
        tmp.close()
        try:
            up.write(tmp.name, format='votable', overwrite=True)
            if verbose:
                print('  chunk {0}/{1}: {2} ids ...'.format(
                    i + 1, n_chunks, len(chunk)))
            job = Gaia.launch_job_async(query, upload_resource=tmp.name,
                                        upload_table_name=upload_name,
                                        verbose=False)
            pieces.append(job.get_results())
        finally:
            os.remove(tmp.name)

    if pieces:
        result = vstack(pieces, metadata_conflicts='silent')
    else:
        result = Table(names=['source_id'], dtype=[np.int64])
    result = _fix_varlength_strings(result)

    if verbose:
        print('{0} of {1} sources have a Bailer-Jones distance'.format(
            len(result), len(ids)))

    if out_file is not None:
        result.write(out_file, format='fits', overwrite=True)
        if verbose:
            print('wrote {0}'.format(out_file))
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--in', dest='infile', required=True,
                    help='cone-match FITS/table containing a source_id column')
    ap.add_argument('--out', help='output FITS path')
    ap.add_argument('--chunk-size', type=int, default=100000)
    ap.add_argument('--distance-table', default='external.gaiaedr3_distance')
    ap.add_argument('--source-id-col', default='source_id')
    ap.add_argument('--login', action='store_true',
                    help='log in to the Gaia archive (recommended for kepler/k2)')
    ap.add_argument('--user')
    ap.add_argument('--credentials-file')
    args = ap.parse_args()

    bailerjones_crossmatch(args.infile, out_file=args.out,
                           chunk_size=args.chunk_size,
                           distance_table=args.distance_table,
                           source_id_col=args.source_id_col,
                           login=args.login, user=args.user,
                           credentials_file=args.credentials_file)


if __name__ == '__main__':
    main()
