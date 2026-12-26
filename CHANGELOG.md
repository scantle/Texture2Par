# Changelog

Changes that affect people running Texture2Par, newest version first. The git history has the full record, including refactoring and tests.

**Changed** lists anything that can affect results, stop a run that used to finish, or need an update to input files.

Dates are when the version number was set, except 2.1.1, which uses its release tag. Entries before 2.1.3 were written afterward from the git history.

## 2.1.3 (2026-12-26)

Mostly a lot of input sanitizing and checking

**Changed**

- A `KHp`, `KVp` or `STp` exponent of 0 now gives the geometric mean.
- MODFLOW models with quasi-3D confining beds (`LAYCBD` not 0) now stop with an error. The confining bed's thickness and textures were being merged into the layer below.
- Dataset files now stop with an error, instead of being misread, when:
  - a 3D file has an unreadable row (the rest of the file was skipped) or no data rows
  - blank lines are followed by more data (the data after them was dropped)
  - a well does not start at interval 1 (its intervals were merged into the previous well)
- Option values are now checked:
  - On/off options do not take a value. `WRITE_VARIANCE FALSE` used to turn the option *on*. To turn an option off, leave it out.
  - `INTERP_ORDER` must be `BEFORE` or `AFTER`.
  - `MAX_LOG_LENGTH` must be greater than 0.
  - The weight file options can only be followed by `TEXT`.

**Added**

- `CK_MEAN_MODE NONE`, for secondary data already converted to estimates of the primary variable.
- `CK_MEAN_MODE GLOBAL`, a new name for `LEGACY_STANDARDIZED`. The old name still works.
- A warning when `SGSIM` is used for cokriging with `CK_MEAN_MODE LIBKRIGING`, which does no standardization when simulating.

**Fixed**

- LPF/UPW files now match what MODFLOW-USG reads:
  - The wetting line (`WETFCT IWETIT IHDWET`) and the `VKCB` values are written when needed.
  - Negative `LAYTYP` values are kept with `THICKSTRT`.
  - `STORAGECOEFFICIENT` is no longer written, because the storage values are specific storage.
  - `NOPARCHECK` is no longer written.
  - UPW files no longer include `WETDRY` arrays.
- Several variables were used before being set. This could cause occasional crashes while reading input, or wells reported as outside the model when `XOFF`, `YOFF` and `ROT` were left out.
- The SVSim and SVIHM examples now run.

**Build**

- Added a gfortran build, in `build_gfortran/`.

## 2.1.2 (2026-12-21)

Shared with some users, but not published as a release. Some builds that report 2.1.2 may also include changes listed under 2.1.3.

**Added**

- Warnings for variograms that are invalid or do not work together in cokriging.
- Comments starting with `#` can follow values on a line in the main input file.

**Fixed**

- Reduced stack memory use in kriging, which could overflow with large datasets.

## 2.1.1 (2026-11-12)

**Changed**

- Includes the aquitard pilot point fix from 2.0.9, which 2.1.0 did not have.
- Pilot point zones are now matched by ID, not just by count. Aquifer and aquitard zones are checked separately, and a mismatch stops the run.
- An HSU name in a 3D dataset that is not in the HSU file now stops the run, as it already did in 2D.
- `Texture2Par.exe` now needs `libiomp5md.dll` in the same folder. The release ZIP includes it.

**Added**

- `WRITE_DATA_ELEV_FILE` writes the model layer elevations at each data point.
- The model output file no longer has to exist before a run. It is created from the template, and a missing template gives a clear error.
- `ONLY_TEXTURE` and `WRITE_NONE` runs no longer need a template.

**Fixed**

- Stack overflow with large datasets, for both kriging and IDW.
- Slow input checks with large datasets.
- Undefined location numbers for missing wells in the dataset files.
- Elapsed time could print as asterisks ([#13](https://github.com/scantle/Texture2Par/issues/13)).

## 2.1.0 (2026-07-06)

Kriging, cokriging and simulation now use [KrigeKit/libkriging](https://github.com/ougx/krigekit).

**Changed**

- Cokriging results differ from 2.0.x, even with the same inputs. See the [migration guide](documentation/version-2.1-migration.md).
- `CORRECT_WEIGHTS` no longer applies to cokriging. It still works for kriging a single variable.
- Secondary data are standardized with local means by default. 2.0.x used global means, which are available with `CK_MEAN_MODE LEGACY_STANDARDIZED`.
- `INTERP_METHOD IDW` no longer applies to pilot points and interbeds, which now use kriging by default. To keep IDW for them, add `PP_INTERP_METHOD IDW` and `IB_INTERP_METHOD IDW`.
- Simple kriging now uses the nearest points set in the variogram block. It used to use every point in the HSU.
- Kriging weight files from 2.0.x cannot be read and need to be written again. File names now include the category, and the files are always text.
- `SGSIM` gives different realizations than 2.0.x for the same `SEED`.

**Added**

- `CK_MEAN_MODE` sets how secondary data are standardized.
- `PP_INTERP_METHOD` and `IB_INTERP_METHOD` set the method for pilot points and interbeds.
- `NTHREADS` runs kriging on more than one thread. Simulation still uses one.
- `SGSIM` works with simple kriging and with cokriging.
- Simple kriging works with secondary data.

## 2.0.9 (2026-08-18)

A fix to the 2.0 code, made after 2.1.0.

**Changed**

- Fixed aquitard pilot points when no pilot point zone file is given. Aquitard layers were using the wrong zone array. Models with aquitards and no zone file should be rerun.

**Fixed**

- The nearest-point search now uses double precision.

## 2.0.8 (2026-06-04)

**Changed**

- Interbed thickness is now interpolated by HSU when subsidence is on. It was using the pilot point interpolation setup instead of its own.

**Fixed**

- 2D and 3D datasets could fail to read when subsidence was off.

## 2.0.7 (2026-05-28)

**Fixed**

- `SGSIM` now works in 3D, and no longer stops at locations with no nearby data.
- With `INFER_LAST_CLASS`, a primary dataset that included the inferred class could be rejected.
- `WRITE_GRID_WEIGHTS` and `READ_GRID_WEIGHTS` are now rejected with any `SGSIM` run, as intended.

## 2.0.6 (2026-05-14)

**Changed**

- With `ANISOTROPIC_SEARCH`, the search for secondary data now uses the secondary variogram's anisotropy. It was using the cross-variogram's.
- The pilot point variogram must now be the last one in the `VARIOGRAM` block.
- `MAX_VSTRUCT` now defaults to 10 instead of 1. Going over the limit gives a clear error.

**Fixed**

- Errors reading variograms with more than one structure, including HSU variograms.

## 2.0.5 (2026-05-13)

**Added**

- `MAX_LOG_LENGTH` accepts a separate value for each dataset.

## 2.0.4 (2026-05-05)

**Changed**

- Aquifer pilot points need a new `KvI` column, right after `Kmax`, when subsidence is on. It sets interbed vertical conductivity, which used to be calculated from the fine-class Kv.

## 2.0.3 (2026-04-29)

**Fixed**

- 3D datasets without an HSU file, which stopped working in 2.0.2.

## 2.0.2 (2026-04-09)

The git tag `ver-2.0.2` points to a commit that reports itself as 2.0.1. The changes below were made after it.

**Changed**

- 3D data points are now assigned to the HSU given in the dataset file.
- 3D dataset files now have one HSU column, instead of one per layer.
- Variograms with a negative nugget or range, a sill that is not positive, or a maximum range smaller than the minimum now stop the run.

**Fixed**

- Errors reading very long lines.

## 2.0.1 (2026-03-20)

**Added**

- With subsidence on, the sum of squared interbed thickness (`IB_THICKSQ`) is written with the other interbed files.

**Fixed**

- Models without aquitards could be treated as having them when no pilot point zone file was given.

## 2.0.0 (2026-03-17)

First full release of Texture2Par 2, a rewrite of version 1. Main differences from version 1:

- A new block-style main input file, which can have any name.
- Any number of texture classes. `INFER_LAST_CLASS` gives the version 1 behavior.
- Cokriging with secondary datasets, such as AEM data.
- 2D (layer-averaged) or 3D interpolation.
- Hydrostratigraphic units, which can each have their own variograms.
- Sequential Gaussian simulation (`SGSIM`).
- Interbed thickness and storage properties for subsidence.
- Texture-only runs (`ONLY_TEXTURE`) and texture data already on the model grid (`READ_GRID`).
