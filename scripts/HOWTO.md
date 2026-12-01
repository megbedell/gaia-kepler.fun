## gaia-kepler.fun

### how I made these matches: DR3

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

---

### how I made the matches: DR4

The methodology for the DR4 cross-matching is similar, but the actual contents of the 
cross-match changed with the influx of new ancillary data products (and the absence, at least so far, 
of Bailer-Jones distances). I (and Claude) wrote a new script, `dr4_match.py`, to 
handle all the DR4-specific data products.

The `dr4_match.py` pipeline writes a minimal format
(IDs, positions, magnitudes, match quality, and pointers to other DR4 data
products) rather than the full Gaia data model, and it has no Bailer-Jones
distances. Usage mirrors `generate_xmatch.py`:
```
python dr4_match.py --catalog exoplanets
python dr4_match.py --catalog kepler --login
python dr4_match.py --catalog k2 --login --skip-existing
python dr4_match.py --catalog kepler --steps combine      # reuse the archive queries
python dr4_match.py --catalog kepler --dry-run            # print the ADQL and exit
```

#### the steps (`--steps targets gaia allsource ancillary validation combine`)

1. `targets`: download the target list from the NASA Exoplanet Archive (Kepler
   stellar, K2 targets, or `pscomppars`).
2. `gaia`: cone search of `gaia_source` around every target (30" for Kepler/K2,
   10" for exoplanets). Only the needed columns are selected; DR4 has no
   `gaia_source_lite`.
3. `allsource`: 10" cone search of `all_source_astrometry` +
   `all_source_photometry`, which also hold the faint and low-quality sources
   left out of `gaia_source`. Used only for the contamination estimate.
4. `ancillary`: for every DR4 source in the match tables, look up which other
   data products exist (`all_source_flags`, the NSS tables, `vari_summary`,
   `rvs_two_body_orbit`, and `gaia_exoplanet_candidates` if it is published).
5. `validation`: look up DR4's own DR3 (`dr3_neighbourhood`) and 2MASS
   (`tmass_psc_xsc_best_neighbour`) counterparts of the 1to1 sources, for the
   debug table only.
6. `combine`: compute separations, choose the one-to-one matches, and write
   the products.

#### match criteria / quality

- **Epochs.** DR4 positions are at J2017.5. Each Gaia position is moved along its
  proper motion to the catalog epoch before computing the separation: J2000 for
  KIC/EPIC, J2015.5 for NExScI (`pm_corrected` records whether a proper motion was
  available).
- **One-to-one.** Per target, adopt the nearest `gaia_source` source within the
  match radius (4" Kepler/K2, 1" exoplanets) whose G agrees with the catalog
  magnitude (`kepmag`, `k2_kepmag`, or `sy_vmag`) to within 2 mag. If two targets
  claim the same source, the nearer keeps it and is flagged `contested` (checked
  per host star, so multi-planet systems are not affected). Blends are kept, not
  dropped, and RUWE is not used.
- **Contamination.** The fraction of G flux within 4" of the target that is not
  from the matched source, summed over `all_source` neighbours (excluding
  duplicates and spurious sources, `quality_flag` bits 3 and 4).

#### outputs

All files go under `--data-dir` (default `../data/`):

| File | Contents |
|---|---|
| `<cat>_dr4_20arcsec.fits`, `_4arcsec.fits` | all target / Gaia pairs within 20" or 4" (Kepler/K2 only) |
| `<cat>_dr4_1arcsec.fits` | all pairs within 1" |
| `<cat>_dr4_1to1.fits` | one vetted DR4 source per target |
| `<cat>_dr4_debug.fits` | validation checks of the 1to1 matches (not for users) |

The intermediate files are `<cat>_dr4_targets.ecsv`, `_gaia_source_cone.fits`,
`_all_source_cone.fits`, `_ancillary.fits`, `_dr3_neighbourhood.fits`, and (Kepler/K2)
`_tmass_psc_xsc_best_neighbour.fits`.

Every column carries a description in the FITS header. Beyond the IDs, positions,
magnitudes and match quality (`ang_dist`, `mag_diff`, `n_gaia_1arcsec`,
`n_gaia_4arcsec`, plus `in_1to1` in the radius tables and `contamination` /
`contested` in the 1to1 table), the tables report which other DR4 products exist
for each source:

- flags from `all_source_flags`: `non_single_star` (bitmask), `has_rvs` and
  `has_epoch_rvs` (0-3 signal level), and `has_epoch_rv`, `has_xp`,
  `has_epoch_xp`, `has_epoch_photometry`, `has_epoch_astrometry`,
  `has_epoch_image`, `has_residual_image`, `has_mcmc_gspphot`;
- `nss_tables`, `ap_tables`, `vari_tables`: comma-separated lists of the NSS,
  astrophysical-parameter and variability tables containing the source (e.g.
  `"two_body_orbit,masses"`), to show where to look next. `vari_tables` lists the
  type-specific tables plus `classifier_result`;
- `nss_solution_types`, `has_rvs_orbit`, `has_vari`, and the `nss_masses`
  probabilities `exoplanet_candidate_hrd_proba` (companion below 20 Jupiter
  masses) and `lowmass_candidate_hrd_proba` (below 80 Jupiter masses);
- `in_exoplanet_candidates`, present only if `gaia_exoplanet_candidates` was
  available (FITS has no null boolean).

#### debug checks

`<cat>_dr4_debug.fits` collects various checks of the 1to1 matches:

- `contamination` vs `contamination_gs` (the same estimate from `gaia_source`
  alone), with `contam_discrepant` where they differ by more than 0.1;
- `dr3_check_nasa` (exoplanets): DR4's DR3 counterpart vs NASA's listed
  `gaia_dr3_id`;
- `dr3_check_previous`: DR4's DR3 counterpart vs our previous DR3 1to1 match,
  read from `<cat>_dr3_1to1.fits` if it exists;
- `tmass_check` (Kepler/K2): DR4's 2MASS best neighbour vs the KIC/EPIC 2MASS
  designation.

Each check is `agree`, `disagree`, `no_match` (no counterpart on our side) or
`no_reference` (nothing to compare against). A summary of the checks and of the
contamination comparison is printed at the end of `combine`.
