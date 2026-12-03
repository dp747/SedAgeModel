# SedAgeModel
README - SedAgeModel.R and SmoothingParameters.R

Dylan Palmer, December 2026

## ======= Purpose ==========

SedAgeModel.R is a script for generating bootstrap sedimentary age models by iteratively fitting cubic I-spline functions to age constraints, which are perturbed in each iteration of 2000 based on assigned error envelopes to propagate uncertainty in the age model. The outputs include a csv with mean age/depth values along with 95% confidence bands, a csv with either sedimentation rates or solid accumulation rates depending on the user’s preference, and a plot of the age models and sed rates. If the user chooses to calculate solid accumulation rates rather than linear sedimentation rates, the script will correct sedimentation rates to remove the effects of compaction. The default compaction parameters are based on Svadlenak et al. (2026) (citation at end of readme), or the user can specify their own. SmoothingParameters.R is a companion script to help select smoothing parameters for each site. 

## ====== Requirements ======

- R (tested with R 4.4.1)
- Packages: `splines2`, `nnls` 

```r
install.packages(c("splines2", "nnls"))
```

`smoothing_sweep.R` uses `parallel::mclapply`, so it runs in parallel on macOS and
Linux. It will not run on Windows unless you set `n_cores <- 1`.

## ===== Quick start =====

From the repository root, using the example data:

bash
# 1. Sweep smoothing parameters (optional)
Rscript SmoothingParameters.R Example_Data_Synthetic Example_Data_SP Example_Data_Synthetic/datatype_parameters.csv Example_Data_Synthetic/hiatus_depths.csv Example_Data_Synthetic/sweep_grid.csv 200 19

(Inputs in this order: Input Directory containing age/depth data; Output directory; datatype parameters; hiatus depths (enter none if none); sweep grid; n iterations per combination; random seed)

# 2. Build age-depth models
Rscript SedAgeModel.R Example_Data_Synthetic Example_out_seed19 solid Example_Data_Synthetic/datatype_parameters.csv Example_Data_Synthetic/Example_Data_SP/smoothing_parameters.csv Example_Data_Synthetic/compaction_parameters.csv Example_Data_Synthetic/hiatus_depths.csv Example_Data_Synthetic/hiatus_proj.csv 19

(Inputs in this order: Input Directory containing age/depth data; Output directory; sedimentation rate calculation method (solid or linear); datatype parameters; smoothing parameters; compaction parameters (enter none if none); hiatus depths (enter none if none); projected hiatus duration (enter none if none); random seed)

Note: arguments can only be omitted and prompted for when running in an interactive
R session. `readline()` returns an empty string under `Rscript`, so supply every
argument on the command line (use `none` for optional files).

### ===== Data files (in the input directory) ===========

Named `SITENAME_DATATYPE.csv`. The site name is the text before the first
underscore. The datatype can be anything listed in the datatype parameters file;
files whose datatype isn't listed are ignored.

| File | Purpose | Columns |
|---|---|---|
| `SITENAME_DATATYPE.csv` | Age-depth tie points | `Age`, `Depth` (or `age_ma`, `ccsfa_m`) |
| `SITENAME_DATATYPE_depthlimit.csv` | Optional depth uncertainty | `Depth_lower`, `Depth_upper` |
| `SITENAME_DATATYPE_agebound.csv` | Optional age uncertainty bounds | `Age_lower`, `Age_upper` |

Rows in the `_depthlimit` and `_agebound` files must be in the same order as the
data file and have the same number of rows. If a datatype has an `_agebound` file,
it overrides `age_err`. Column names are not case sensitive for the data file.

Datatype parameters:

One row per datatype. Used by both scripts.

| Column | Description |
|---|---|
| `datatype` | Datatype name, matching the file names |
| `age_err` | Half-width of the uniform age perturbation (Ma). Leave blank for no perturbation |
| `pch`, `col`, `cex` | Optional plotting style (main script only; defaults to black dots) |

```
datatype,age_err,pch,col,cex
pmag,0.01,16,black,1
nano,0.1,18,red,1.2
foram,0.2,18,blue,1.2
```

Smoothing parameters (main script):

| Column | Description |
|---|---|
| `Site` | Site name |
| `lambda_penalty` | Second-difference penalty weight |
| `knots/Ma` | Maximum knots per Ma |
| `pts/knot` | Minimum data points per knot |

This is the format `smoothing_sweep.R` writes. A site missing from the file falls
back to defaults (`0.1`, `3`, `5`) with a warning.

Site parameters (optional, main script, `solid` rate method only):

| Column | Description |
|---|---|
| `SITENAME` | Site name |
| `phi0` | Surface porosity |
| `lambda` | Porosity-depth decay length (m) |

Sites missing from the file use the defaults `phi0 = 0.663`, `lambda = 1399`.

Hiatus depths (optional):

Two columns: site name, then hiatus depth. Column names are overwritten by position
to `Site`, `Hiatus_Depth`. Sites not listed are modelled without a hiatus.

Hiatus projections (optional):

| Column | Description |
|---|---|
| `Site` | Site name |
| `Upper` | Younger age of the hiatus (Ma) |
| `Lower` | Older age of the hiatus (Ma) |

Only used for sites that also have a hiatus depth. Only the first row per site is
used, and `Lower` must be greater than `Upper`. If a site has no row, the hiatus
ages are drawn stochastically between the data above and below the hiatus.

Sweep grid (sweep script):

One row per swept parameter, each with `min`, `max` and `by`.

```
parameter,min,max,by
lambda_penalty,0,1,0.1
knots_per_ma,1,6,1
pts_per_knot,3,6,1
```
Note: to increase model complexity and closeness of fit, lower pts_per_knot and lambda_penalty and increase knots_per_ma

## Running the scripts

### `age_depth_model.R`

```
Rscript age_depth_model.R <input_dir> <output_dir> <rate_method> <datatype_params>
                          <smoothing_params> <compaction_params> <hiatus_depths>
                          <hiatus_projections> <seed>
```

| Argument | Required | Notes |
|---|---|---|
| `input_dir` | yes | Directory containing the data files |
| `output_dir` | yes | Created if it doesn't exist |
| `rate_method` | yes | `solid` or `linear` |
| `datatype_params` | yes | CSV path |
| `smoothing_params` | yes | CSV path |
| `compaction_params` | optional if ‘solid’ | CSV path or `none` |
| `hiatus_depths` | no | CSV path or `none` |
| `hiatus_projections` | no | CSV path or `none` |
| `seed` | no | Integer. If blank, a random seed is drawn and printed |

### `smoothing_sweep.R`

```
Rscript smoothing_sweep.R <input_dir> <output_dir> <datatype_params>
                          <hiatus_depths> <sweep_grid> <n_iter> <seed>
```

| Argument | Required | Notes |
|---|---|---|
| `input_dir` | yes | Directory containing the data files |
| `output_dir` | yes | Created if it doesn't exist |
| `datatype_params` | yes | Same file as the main script |
| `hiatus_depths` | no | CSV path or `none` |
| `sweep_grid` | yes | CSV path |
| `n_iter` | no | Bootstrap iterations per parameter combination (default 200) |
| `seed` | no | Integer. If blank, a random seed is drawn and printed |

## Outputs

### Main script (per site)

| File | Contents |
|---|---|
| `SITE_agemodel.csv` | `Age`, `MeanDepth`, `LowerCI`, `UpperCI` |
| `SITE_sedrates.csv` | `Age`, `MeanRate`, `LowerCI`, `UpperCI` (m/Ma) |
| `SITE_AgeDepthPlot.png` | Age-depth model and rate curve |

Bands are 95% intervals (2.5th to 97.5th percentiles) across bootstrap replicates.
For sites with a hiatus, outputs contain separate segments above and below the
hiatus, and values beyond each segment are `NA`.

### Sweep script

| File | Contents |
|---|---|
| `SITE_sweep_results.csv` | One row per parameter combination: mean log residual norm, mean log roughness norm, `n_valid`, normalised `x`, `y`, and `utopia_dist` |
| `SITE_score_matrix.csv` | `utopia_dist` by `lambda_penalty` (rows) and knots/points combination (columns) |
| `best_parameters_summary.txt` | The best combination for each site |
| `smoothing_parameters.csv` | The best combination per site, ready for the main script |

## Method notes

- **Age-depth model.** Each bootstrap replicate perturbs tie-point ages (and depths,
  where depth limits are supplied) within their uncertainty, keeping stratigraphic
  order. A monotone cubic I-spline is then fitted by non-negative least squares
  with a second-difference roughness penalty, so modelled depth never decreases
  with age.
- **Rates.** `linear` gives linear sedimentation rate (m/Ma). `solid` gives solid
  accumulation rate, correcting for the porosity-depth profile using `phi0` and
  `lambda`.
- **Hiatuses.** The data are split at the hiatus depth, each side is fitted
  separately with a soft anchor at the hiatus, and replicates with invalid
  stratigraphy are rejected. Hiatus age bounds come from the projections file if
  available, otherwise from stochastic anchors.
- **Sweep.** For each site and parameter combination, the script computes the mean
  log residual norm and mean log roughness norm across bootstrap replicates,
  normalises both to 0-1 across the grid, and picks the combination with the
  smallest distance to the origin (the best possible fit and smoothness).

## Reproducibility

Both scripts set `RNGkind("L'Ecuyer-CMRG")` and `set.seed(seed)`. The sweep passes
`mc.set.seed = TRUE` to `mclapply`, so results repeat for the same seed and the
same number of cores. Changing the number of cores may change results. If no seed
is supplied, the random seed is printed so the run can be repeated.

## Troubleshooting

- **`replacement has 1 row, data has 0` (sweep).** Every fit failed for that site.
  Check that each side of a hiatus has at least 2 points, that each segment spans
  at least about 0.04 Ma, that `Age` and `Depth` contain no blanks or text, and
  that the grid isn't too demanding for a small dataset (try smaller
  `knots_per_ma` and `pts_per_knot`).
- **A site isn't detected.** Check that the file name follows
  `SITENAME_DATATYPE.csv` and that the datatype is listed in the datatype
  parameters file.
- **Hiatus settings ignored.** Site names must match exactly between the data
  files and the hiatus files. A mismatch fails silently.
- **Prompts don't appear under `Rscript`.** Supply all arguments, using `none` for
  optional files.

## Known limitations

- The bootstrap in the main script runs sequentially.
- Only the first row per site is used in the hiatus projections file.
- Site names that don't match across files are not reported.
- The sweep requires macOS or Linux.

## Citation for default compaction parameters:

Svadlenak, H., Parnell-Turner, R., Morris, M., 2026. A global evaluation of lithology-dependent marine sediment compaction parameters and their
uncertainties. Geochemistry, Geophysics, Geosystems 27, e2025GC012739.

