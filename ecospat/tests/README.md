# ecospat regression tests

The 48 testthat scripts cover Ensembles of Small Models (ESMs), community cross-validation (CCV), the Boyce index, the Epred probability transformation, and public API compatibility. **Science** marks scripts that check expected numerical or statistical behavior. These regressions check the implemented methods on controlled examples.

## Boyce index

| Script | Purpose and key assertions |
| --- | --- |
| **Science** [test-boyce-coverage.R](testthat/test-boyce-coverage.R) | Checks closed endpoints, coverage over actual suitability values on two scales, and when incomplete coverage makes a score undefined without removing plot diagnostics. |
| **Science** [test-boyce-duplicates.R](testthat/test-boyce-duplicates.R) | Checks which consecutive duplicate predicted-to-expected ratios are removed, and the resulting score and diagnostic selection. |
| **Science** [test-boyce-fixed-classes.R](testthat/test-boyce-fixed-classes.R) | Checks counts and scores for fixed classes and manual cuts, including exact boundary assignment, empty intervals, and alignment of Pearson midpoints. |
| [test-boyce-input-validation.R](testthat/test-boyce-input-validation.R) | Checks invalid vectors, flags, methods and window settings, as well as accepted empty, constant and raster inputs. |
| **Science** [test-boyce-moving-windows.R](testthat/test-boyce-moving-windows.R) | Checks moving-window placement and upper-tail coverage against independent controls, including a sign-reversal example. Also verifies the public signature and return fields. |
| [test-boyce-plotting.R](testthat/test-boyce-plotting.R) | Checks that enabling plots preserves diagnostic values and warnings and does not inherit selection indices from the caller. |
| **Science** [test-boyce-raster.R](testthat/test-boyce-raster.R) | Checks single-layer suitability extraction, exclusion of missing background cells from the denominator, and explicit rejection of invalid presence coordinates. |
| **Science** [test-boyce-undefined-ratios.R](testthat/test-boyce-undefined-ratios.R) | Distinguishes zero, infinite and undefined predicted-to-expected ratios and checks their effect on correlations and plots. |

## ESM fitting and evaluation

| Script | Purpose and key assertions |
| --- | --- |
| **Science** [test-esm-native-glm.R](testthat/test-esm-native-glm.R) | Compares weighted quadratic GLM fits and predictions with direct fits. Checks pair identity, invalid data, nonconvergence and RNG state. |
| **Science** [test-esm-native-gam.R](testthat/test-esm-native-gam.R) | Checks GAM smoothing and convergence, member selection and mixed ensembles, and compares fits and RNG state with direct fits. |
| **Science** [test-esm-native-gbm.R](testthat/test-esm-native-gbm.R) | Checks cross-validated tree selection, member selection and reproducibility, including direct GBM fits and RNG state. |
| **Science** [test-esm-native-rf.R](testthat/test-esm-native-rf.R) | Checks random forest sampling weights, pair identities, ensemble selection, and agreement with direct fits and RNG state. |
| **Science** [test-esm-native-ensemble.R](testthat/test-esm-native-ensemble.R) | Checks six bivariate GLMs against independent AUC-weighted ensemble calculations and checks perfect-score cases and saved results. |
| **Science** [test-esm-native-weighting.R](testthat/test-esm-native-weighting.R) | Checks metric-based weighting, member and algorithm thresholds, undefined scores and invariance to algorithm order. |
| **Science** [test-esm-ensemble-weighting.R](testthat/test-esm-ensemble-weighting.R) | Checks named weights and ordering invariance for tabular and raster ensembles. |
| **Science** [test-esm-auc-orientation.R](testthat/test-esm-auc-orientation.R) | Checks AUC ranking direction, ties and standard errors, and traces the effect of corrected AUC on ESM weights, predictions and CCV ensembles. |
| **Science** [test-esm-partition-identities.R](testthat/test-esm-partition-identities.R) | Checks named and positional split identities, independent stratified draws and RNG, rounding and rejection of impossible splits. |
| **Science** [test-esm-pooling.R](testthat/test-esm-pooling.R) | Checks held-out averages per observation, coverage with missing predictions, identity matching, member selection and unavailable metrics. |
| **Science** [test-esm-automatic-pooling.R](testthat/test-esm-automatic-pooling.R) | Checks automatic pooling arithmetic and full, partial and unavailable result status, with preserved RNG and saved results. |
| **Science** [test-esm-threshold.R](testthat/test-esm-threshold.R) | Checks Full-model threshold grids and scales, Boyce crossing midpoints, ties, constant predictions and missing diagnostics. |
| **Science** [test-esm-var-contrib.R](testthat/test-esm-var-contrib.R) | Checks pair-weight contributions across engines, mixed weights matched by name, and the distinction between evaluated zeros and unavailable members. |
| **Science** [test-esm-mixed-contributions.R](testthat/test-esm-mixed-contributions.R) | Checks zero counts in mixed contribution outputs and verifies that storing evaluated zeros leaves projection, response and pooling results unchanged. |

## ESM deployment, recovery and interfaces

| Script | Purpose and key assertions |
| --- | --- |
| [test-esm-input-contracts.R](testthat/test-esm-input-contracts.R) | Checks early rejection of retired input forms and unsupported projection settings before fitting, loading, writes or RNG use. |
| [test-esm-memory-first.R](testthat/test-esm-memory-first.R) | Exercises the default native workflow in memory and checks explicit persistence and readback in another session. |
| [test-esm-public-interface.R](testthat/test-esm-public-interface.R) | Checks public defaults, metadata, automatic splits, help signatures and execution and cleanup of a published example. |
| [test-esm-partial-fitting.R](testthat/test-esm-partial-fitting.R) | Induces fit and prediction failures and checks that original slots and surviving results remain intact, with useful failure diagnostics and no retry or RNG reset. |
| **Science** [test-esm-partial-ensemble.R](testthat/test-esm-partial-ensemble.R) | Checks ensemble evaluation over surviving fits and runs, separates validation diagnostics from Full-model deployability, and distinguishes unavailable scores from evaluated zeros. |
| **Science** [test-esm-partial-projection.R](testthat/test-esm-partial-projection.R) | Checks that tabular and raster deployment use the surviving models and named weights, including per-observation missingness, masks and geometry. Exercises invalid model metadata and missing resources. |
| **Science** [test-esm-raster-projection.R](testthat/test-esm-raster-projection.R) | Compares raster members and ensembles with tabular and reference predictions and checks degenerate GLM and GAM probabilities. |
| **Science** [test-esm-response-curves.R](testthat/test-esm-response-curves.R) | Checks environmental gradients, reference statistics, weighted Full-model predictions, and graphics state and cleanup with missing or failed curves. |

## CCV partitioning, routing and fitting

| Script | Purpose and key assertions |
| --- | --- |
| **Science** [test-ccv-constrained-partitions.R](testthat/test-ccv-constrained-partitions.R) | Checks feasible and impossible constrained splits, best-candidate and tie handling, singleton dimensions and RNG state. |
| **Science** [test-ccv-eligibility-counts.R](testthat/test-ccv-eligibility-counts.R) | Checks per-fold presence and absence counts for equal and unequal folds, exact eligibility boundaries and effects on constrained split selection. |
| [test-ccv-hybrid-routing.R](testthat/test-ccv-hybrid-routing.R) | Checks identity-preserving assignment to SDM, ESM or excluded routes and diagnostics for single-route cases. |
| [test-ccv-native-only.R](testthat/test-ccv-native-only.R) | Checks early rejection of unsupported SDM members and that ESM-only mode bypasses standard SDM fitting. |
| **Science** [test-ccv-native-algorithms.R](testthat/test-ccv-native-algorithms.R) | Compares CCV ESM results against direct native ESM fits. Checks four-algorithm combination, named weights and partially or wholly unavailable fits. |
| [test-ccv-native-hybrid.R](testthat/test-ccv-native-hybrid.R) | Exercises mixed and single-route communities, preserving species identity and availability across SDM and ESM fits. Checks early rejection of unsupported options. |
| **Science** [test-ccv-native-sdm-glm.R](testthat/test-ccv-native-sdm-glm.R) | Checks full-predictor quadratic GLMs and factor effects, independent scoring and importance arithmetic, and run identity after failures. |
| **Science** [test-ccv-native-sdm-gam.R](testthat/test-ccv-native-sdm-gam.R) | Compares smooths and factor effects with direct mgcv fits and checks scoring, permutation importance, small samples and nonconvergence. |
| **Science** [test-ccv-native-sdm-gbm.R](testthat/test-ccv-native-sdm-gbm.R) | Checks weighted cross-validation and tree selection, independent prediction, scoring and importance calculations, RNG behavior and failed fits. |
| **Science** [test-ccv-native-sdm-rf.R](testthat/test-ccv-native-sdm-rf.R) | Checks unweighted bootstrap and full-forest calibration predictions, independent scores and importance, factor handling and failure behavior. |
| **Science** [test-ccv-native-sdm-ensemble.R](testthat/test-ccv-native-sdm-ensemble.R) | Checks named multi-engine weights, real fit and permutation oracles, partial failures, public dimensions and saved results. Includes version-specific biomod2 reference checks. |

## CCV outputs and community evaluation

| Script | Purpose and key assertions |
| --- | --- |
| **Science** [test-ccv-community-evaluators.R](testthat/test-ccv-community-evaluators.R) | Checks binary and probabilistic metrics, including independent enumeration, Sørensen and oriented AUC. Covers thresholds, denominators, null pools and distinctions among missing, excluded and observed-zero values. |
| **Science** [test-ccv-esm-contributions.R](testthat/test-ccv-esm-contributions.R) | Checks the CCV contribution statistic, named pair and algorithm alignment, threshold-excluded zeros and undefined weights or normalization. |
| **Science** [test-ccv-weight-normalization.R](testthat/test-ccv-weight-normalization.R) | Checks global and row-specific normalization, unavailable members, permutation importance, and missingness through downstream evaluation. |
| [test-ccv-result-assembly.R](testthat/test-ccv-result-assembly.R) | Checks prediction means, site/species/run identity, binary output missingness and the absence of automatic writes. |
| [test-ccv-public-interface.R](testthat/test-ccv-public-interface.R) | Checks signatures and defaults against help, runs published examples and exercises the default ESM route. |
| **Science** [test-epred-native.R](testthat/test-epred-native.R) | Checks threshold boundaries, missing values and aggregation, with an optional comparison against biomod2's transformation. |

## Public API compatibility

| Script | Purpose and key assertions |
| --- | --- |
| [test-public-names.R](testthat/test-public-names.R) | Checks the exact 136-export set and all 68 historical and canonical pairs for identical functions, exact documented signatures and shared help. |

## Running the tests

Run from the ecospat package directory containing `DESCRIPTION`. Install the package dependencies and testthat first. To check a source archive, from a writable build directory:

```sh
R CMD build /path/to/ecospat
R CMD check --no-manual --no-stop-on-test-error ecospat_4.1.4.9000.tar.gz
```

For a quicker source-tree run, with testthat and pkgload installed, use the commands below from the package directory. The filter matches the filename without `test-` and `.R`. Omit it to run all scripts.

```sh
Rscript -e 'testthat::test_local()'
Rscript -e 'testthat::test_local(filter = "^boyce-raster$")'
```

Run individual tests through testthat so shared fixtures and package context are loaded. [testthat.R](testthat.R) is the package-check entry point. The helpers provide [CCV serialization](testthat/helper-ccv-roundtrip.R), [partial ESM fixtures](testthat/helper-esm-partial.R), [native model comparisons](testthat/helper-native-models.R) and [public help checks](testthat/helper-public-rd.R).

Optional biomod2 comparisons skip when it is absent. The historical ensemble comparison specifically requires biomod2 4.2-6-2.
