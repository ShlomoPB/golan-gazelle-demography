# Mountain gazelle camera-trap replication package

This package supports the revised manuscript on sex- and age-specific
spatiotemporal responses of mountain gazelles to wolf and golden jackal
activity. It separates the primary results from reviewer sensitivity analyses.
Camera detections and modelled activity indices are not counts of unique animals.

## Five-minute quick start

From the repository root, after installing R and `data.table`:

```sh
Rscript R/verify_publication_results.R
Rscript R/generate_release_tables.R
Rscript R/verify_revision_release_numbers.R
```

The commands require neither Git LFS nor model refits. They verify the
archived counts and effects, then produce table-ready CSVs in `release_tables/`.
See the [item map](MANUSCRIPT_MAP.md) for individual figures and what can
be regenerated. `R/verify_revision_release_numbers.R` reports the known
manuscript rounding discrepancy. `SOFTWARE.md` documents packages for
additional steps, not quick-start requirements.

## Data access and archived fits

- Analyses use derived gazelle events, camera-round counts and covariates,
  archived predator indices, and saved numeric estimates. The event file
  retains the 3,925 class-specific rows but no latitude or longitude.
- The [0.05-degree station grid](data/display/camera_grid_0p05deg.csv) is for
  Figure 1 display only. For the authoritative station coordinates, contact
  the authors on reasonable request. The full labelled distance matrix is
  not distributed; the residual-test results are included.
- The [large-file manifest](LARGE_FILES.csv) identifies the fits staged for
  Zenodo. **Zenodo DOI/link: pending.** No fit download is needed for the
  quick start. Before deposit, fit objects must be cleared for release;
  objects containing restricted data are not covered by this public license.
- Raw Camelot exports, human-detection records, photos, manuscripts and
  working drafts are not included. Site-level human activity and other
  derived predictors are included where needed to reproduce the models.

Original code is [MIT licensed](LICENSE); approved data and documentation
are [CC BY 4.0](DATA_LICENSE.md), subject to the exclusions there. Cite this
package using [CITATION.cff](CITATION.cff).
