## gaia-kepler.fun

### how I made these matches

I've gone through a few iterations of cross-match techniques.

The original code for generating matches through CDS XMatch is contained in `query.py`. This code is now deprecated. I left off using CDS XMatch because it does not return the full Gaia data model. Around the same time, I extended the matching to include distances from [Bailer-Jones](https://arxiv.org/abs/1804.10121).

The whole thing is now driven by a single top-level script, **`generate_xmatch.py`**, which runs all four steps below end to end for a given catalog (`kepler`, `k2`, or `exoplanets`). 
```
python generate_xmatch.py --catalog exoplanets
python generate_xmatch.py --catalog kepler --login
python generate_xmatch.py --catalog k2 --login
```

`--login` uses your free Gaia archive account and is recommended for the large
Kepler/K2 target lists; anonymous is fine for the
~4k confirmed-planet hosts. All intermediate and final products are written
under `../data/`.

Each step writes an intermediate file, so a run can be resumed or a single step
re-run without repeating the expensive archive jobs:

```
# re-run only the final combine step, reusing the step 1-3 outputs on disk
python generate_xmatch.py --catalog kepler --steps combine

# run everything, but skip any step whose intermediate already exists
python generate_xmatch.py --catalog kepler --skip-existing --login
```

The four steps (`--steps nasa gaia bailerjones combine`) are:

#### 1. `nasa`: download target lists (`nasa_tables.py`)

`get_nasa_table()` downloads the full parameter table for the catalog from the
[NASA Exoplanet Archive TAP service](https://exoplanetarchive.ipac.caltech.edu/docs/TAP/usingTAP.html):

- Kepler long-cadence targets &rarr; `q1_q17_dr25_ks` (DR25 Kepler stellar), with candidate dispositions from `q1_q17_dr25_koi`
- K2 targets &rarr; `k2targets`, with candidate dispositions from `k2pandc`
- confirmed planets &rarr; `pscomppars` (note: this is the composite one-row-per-planet table, as opposed to the fully self-consistent one-row-per-reference `ps` table)

As a part of this process, the RA/Dec columns are renamed to the pipeline convention 
(`ra_kic`/`ra_epic`/`ra_nasa`) and saved as a separate coordinate list for upload in step 2.

#### 2. `gaia`: Gaia cross-match with the archive (`gaia_crossmatch.py`)

In this step, we use the NASA Exoplanet Archive source coordinates to perform the 
cross-match with Gaia with a wide (30 arcsecond) search radius. This is done 
through `astroquery.gaia`. This initial cross-match is very simple and does not 
consider the propagated motion between Kepler and Gaia epochs; that step will come in 
later during `combine`. Here's the ADQL query used, in case you wish to reproduce this 
interactively on the Gaia archive:

```
SELECT gaia.*, tbl.<id>, tbl.<ra>, tbl.<dec>,
  DISTANCE(tbl.<ra>, tbl.<dec>, gaia.ra, gaia.dec) AS angdist
FROM tap_upload.<name> AS tbl
JOIN gaiadr3.gaia_source_lite AS gaia
  ON 1=CONTAINS(POINT(tbl.<ra>, tbl.<dec>),
                CIRCLE(gaia.ra, gaia.dec, 30./3600.))
```

(output e.g. `../data/kepler-dr3-30arcsec.fits`.)

#### 3. `bailerjones`: Bailer-Jones distance cross-match (`bailerjones_crossmatch.py`)

This step fetches the estimated Gaia source distances from Bailer-Jones et al. (2021).
For (E)DR3 the Bailer-Jones distances live in the Gaia archive
itself (`external.gaiaedr3_distance`), so `bailerjones_crossmatch()` uploads the
unique `source_id`s from the step-2 output and does a simple join:

```
SELECT bj.* FROM tap_upload.<name> AS t
JOIN external.gaiaedr3_distance AS bj ON t.source_id = bj.source_id
```

(output e.g. `../data/kepler_30arcsec_dist.fits`.)

#### 4. `combine`: combining into final data products (`generate_xmatch.py`)

The combine step (formerly `build_tables_w_dist.make_full_tables`) is now part of
`generate_xmatch.py` itself. It:

- cleans and joins the three sources (Gaia + Bailer-Jones + NASA);
- computes the NASA&harr;Gaia angular separation, propagating Gaia proper
  motions back to the KIC/EPIC/NExScI J2000 epoch for sources with net PM
  &ge; 1 mas/yr;
- writes radius-cut subsets -- `<prefix>20arcsec.fits` and `<prefix>4arcsec.fits`
  for Kepler/K2, `<prefix>4arcsec.fits` for confirmed planets;
- selects a vetted one-to-one match for the `1to1` table (the nearest and the
  closest-in-magnitude Gaia source must agree, separation &le; 1", |&Delta;mag|
  &le; 2) and writes it to `<prefix>1to1.fits`. The brightness check differences
  our Gaia G against the NASA Kepler magnitude (Kepler/K2) or the
  V magnitude (confirmed planets).
- adds a **`contamination`** column to the `1to1` table: the estimated fraction
  of aperture flux from non-primary Gaia sources falling within one Kepler pixel
  (~4") of the target -- i.e. the blend fraction.

##### Notes on column naming

The NASA Exoplanet Archive does include its own Gaia cross-match for the confirmed 
planets table. I rename these to `gaia_dr3_id_nasa` and `gaia_dr2_id_nasa` to make
the provenance clear.
