# What this repository changes, relative to the original analysis scripts

The original analysis was run as four scripts (`GWAS.R`, `RNmodel_scenario_I.R`,
`RNmodel_scenario_II.R`, `RNmodel_scenario_III.R`) with hard-coded paths and
pre-computed intermediate files. The code here does the same analysis, but the
following things were changed deliberately. The first item is the one that
affects the published numbers; the others affect reproducibility and run time.

## 1. The association scan now runs inside each training set

**Original.** `GWAS.R` ran BLINK once on all genotyped lines, wrote
`GWAS_BLUE_All_Ordered.csv` and `GWAS_BLUE_Rest_SNP.csv`, and from those built
`GRM_500/1000/2000/3000/5000_SNPs.csv` and
`GRM_510/1010/2010/3010/5010_SNPs.csv`. Those matrices were then used in all 100
cross-validation replicates of Scenarios II and III.

**Consequence.** Every replicate's test lines had contributed their phenotypes
to the scan that chose the markers, so the predictive abilities of Scenarios II
and III are optimistic, while Scenario I, which uses no association output, is
not affected. The comparison between scenarios is therefore biased in favour of
the scenarios the paper reports as better.

**Here.** `R/run_scenario.R` recomputes stage-one BLUEs from the training
records only, reruns the scan on those, and rebuilds the marker sets inside
every replicate. Under CV1 the test lines are absent from the scan altogether.
`tests/test_no_leakage.R` asserts this.

If the published numbers are to be kept, the honest description is "markers
selected on the full data set" and the inflation should be acknowledged. Running
`run_all.R` as it stands gives the unbiased version, and the difference between
the two is itself worth reporting.

## 2. The metrics are computed in the code that fits the models

**Original.** Only `cor()` was saved per replicate; RMSE and NDCG were computed
elsewhere, and NDCG's transformation of rAUDPC into a gain was not recorded in
the scripts.

**Here.** `R/utils_metrics.R` defines PCC, RMSE, NDCG@k and the bias slope in
one place, states that the gain is `1 - rAUDPC` and that candidates are ranked
by ascending predicted rAUDPC, and adds the random-ranking baseline that makes
the NDCG floor explicit. Every metric is computed on the masked records of all
environments together, as in the paper.

## 3. The partitions are shared across scenarios

**Original.** `set.seed(j)` was called in each script, which does make the
partitions comparable, but nothing recorded or tested that. Scenario III also
used a different set of linear predictors from Scenarios I and II: those two
scripts began with a marker-free line effect as `ETA_1`, so `ETA_2` meant the
main-effects model there and the additive-by-environment model in Scenario III.

**Here.** `R/utils_cv.R` builds the partition from the replicate number alone,
and the three linear predictors carry the same names (`M1`, `M2`, `M3`) in
every scenario, so a row of `metrics_summary.csv` is unambiguous and the paired
*t*-test in step 07 is valid. The marker-free line effect is not fitted: the
three reported models are the ones the study compares.

## 4. Marker quality control is part of the pipeline

**Original.** The genotype file was already filtered; the filters were not in
the code, so they could not be reported or repeated.

**Here.** `qc_markers()` applies call rate and MAF filters, drops monomorphic
markers, mean-imputes what is left, and writes
`results/marker_qc_cascade.csv`, which is the table a reviewer asks for.

## 5. Longer MCMC chains

**Original.** `nIter = 1000`, `burnIn = 100` for models with up to four variance
components.

**Here.** 12,000 iterations, 2,000 burn-in, thinning 5 by default. BGLR's
`saveAt` files hold the sampled variance components so the chains can be
checked. The original setting is still reachable through the configuration, for
reproducing the published run exactly.

## 6. Run time

**Original.** The record-level kernels (`n_records x n_records`) were rebuilt
and re-decomposed by BGLR for every model and every replicate.

**Here.** For balanced data the kernels are obtained analytically from the
line-level matrices and the eigendecomposition is shared by the four models of a
replicate, which is roughly a factor of 27 on the decomposition with three
environments. `tests/test_kernels.R` verifies the shortcut against the direct
construction, and `cfg$fast_eigen <- FALSE` turns it off.

## 7. Things that were kept unchanged on purpose

* VanRaden relationship matrices through `rrBLUP::A.mat` with mean imputation.
* Environments fitted as fixed effects.
* The Hadamard-product definitions of the additive-by-environment and
  additive-by-additive kernels.
* Ten peak markers as the GWAS output, and the 500/1,000/2,000/3,000/5,000
  marker densities, so Scenario III reproduces the 510/1,010/2,010/3,010/5,010
  sets.
* `set.seed(j)` for replicate *j*.

## 8. Not included

No figures. Every step writes csv files only, so the manuscript figures can be
drawn in whatever style the journal asks for, from
`predictions_scenario_*.csv` and `metrics_summary.csv`.


The interaction matrices between the ten peak markers (`First_Order_
Interactions.txt`, `Second_Order_Interactions.txt`, 45 pairwise and 120
three-way products) were built by the original `GWAS.R` but never entered any of
the three scenarios, so they are not reproduced here. If those terms belong in
the study, they should be added as a fourth scenario with their own fixed-effect
block and their own cross-validated comparison.
