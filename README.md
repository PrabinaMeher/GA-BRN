# GA-BRN: GWAS-Assisted Bayesian Reaction Norm genomic prediction

Reproducible code for genomic prediction of spot blotch (*Bipolaris sorokiniana*)
resistance in bread wheat, evaluated as relative area under the disease progress
curve (rAUDPC) in three environments.

The repository implements the three ways of carrying genome-wide association
output into a Bayesian reaction norm model that the study compares, together
with the cross-validation, the metrics and the significance tests.
It is written so that the whole analysis can be reproduced from the three input
files with one command, and so that the framework can be applied to another
trait or crop by editing one configuration file.

---

## 1. The question the code answers

A genome-wide association scan tells you which markers are associated with the
trait. There are three ways of using that information in a whole-genome
prediction model, and they are not equivalent:

| Scenario | Peak markers | Relationship matrix | What it isolates |
|---|---|---|---|
| **I** | not used | all quality-controlled markers | baseline: no association information |
| **II** | fixed effects, unshrunk | the next `density` markers of the ranking, peaks removed | enriched matrix **and** unshrunk peaks |
| **III** | inside the matrix | the top `density + k` markers of the ranking | enriched matrix only |

Because the three scenarios share the same cross-validation partitions, the gain
decomposes exactly:

```
(II - I)        total gain from using association output
  = (III - I)   gain from enriching the relationship matrix for associated markers
  + (II - III)  gain from releasing the peak markers from shrinkage
```

`scripts/07_summarise_metrics.R` writes that decomposition to
`results/gain_decomposition.csv`. In the published analysis almost all of the
gain came from the first term, which is why Scenario III is reported alongside
Scenario II rather than as an afterthought.

## 2. Models

Each scenario is fitted with the same three nested linear predictors
(Jarquín *et al.* 2014, *Theor Appl Genet* 127:595-607), using BGLR
(Pérez & de los Campos 2014, *Genetics* 198:483-495):

```
M1 : y = Env + K_G                                                  main effects
M2 : y = Env + K_G + K_GE                                           + additive x environment
M3 : y = Env + K_G + K_GE + K_GG                                    + additive x additive
```

with record-level kernels `K_G = Z_g G Z_g'`, `K_GE = K_G ∘ Z_e Z_e'` and
`K_GG = Z_g (G ∘ G) Z_g'`, where `G` is a VanRaden additive genomic
relationship matrix. In Scenario II the peak markers enter every model as an
unshrunk fixed effect.

## 3. Cross-validation

* **CV1** — a random 10 % of the **lines** is drawn and all of their records are
  masked: prediction of lines never evaluated in the field.
* **CV2** — a random 10 % of the **records** is drawn within each environment:
  sparse testing, where a line is usually observed in the other environments.

100 replicates by default. Replicate *j* draws its partition from
`set.seed(seed_base + j)`, independently of scenario, marker density and model,
so every comparison between scenarios is paired by replicate, which is what the
paired *t*-test in step 07 assumes.

**The association scan is re-estimated inside every training set.** Ranking the
markers once on all lines and then cross-validating lets the phenotypes of the
test lines choose the markers, which inflates predictive ability; under CV1 this
implementation keeps the test lines out of the stage-one BLUEs and therefore out
of the scan entirely (`tests/test_no_leakage.R` checks this). This is the main
difference between the code here and a straightforward implementation, and it
costs most of the run time.

## 4. Metrics

| Metric | Meaning |
|---|---|
| `PCC` | Pearson correlation between observed and predicted rAUDPC |
| `RMSE` | root mean squared error, on the rAUDPC scale |
| `NDCG@10` | normalised discounted cumulative gain of the 10 lines the model calls most resistant |
| `Bias` | slope of observed on predicted (1 = unbiased) |

rAUDPC is a disease score, so **low is the desirable phenotype**. The NDCG
therefore ranks candidates by *ascending* predicted rAUDPC and uses the
resistance score `1 − rAUDPC` as the relevance (gain). That bounded gain gives
NDCG a high floor, so `ndcg_random_baseline()` reports the NDCG a random
ranking would already achieve; quote the two together.

Every metric is reported both pooled over the masked records and computed within
each environment and then averaged. Pooling lets the differences between
environment means contribute to the correlation, and the gap is not small: in the bundled example the same
model can show a pooled PCC near 0.4 and a within-environment PCC near 0.2,
because predicting the three environment means alone already correlates with
the data. Quote the within-environment value when the question is whether the
model separates lines, and say which of the two a reported number is.

## 5. Input files

Three tab-separated files. `data/README.md` is the full data dictionary;
`data/example/` holds a hypothetical data set in exactly this format.

**Phenotypes** (`Pheno_rAUDPC_BLUEs.txt`) — **adjusted relative AUDPC**, one
value per line per environment. Adjusted means: double-digit Saari-Prescott
scores converted to severity, integrated over the scoring window by the
trapezoidal rule, divided by the maximum attainable area so that windows of
different length are comparable, corrected for the bed of the augmented design
through the repeated check, and freed of the part that days to heading
explains. The values are bounded between 0 and 1 and **low means resistant**.

```
Genotype    Environment   rAUDPC
GID000001   E1            0.3301
GID000001   E2            0.4120
```

**Genotypes** (`Genotype_matched_cleaned.txt`) — lines in rows, markers in
columns, coded 0/1/2 as counts of one allele, first column `Taxa`:

```
Taxa        1A_1158042  1A_1158055  ...
GID8776485  2           2           ...
```

**Map** (`SNP_map_matched.txt`):

```
SNP          Chromosome  Position
1A_1158042   1A          1158042
```

If you hold plot-level scores rather than the adjusted phenotype,
`scripts/01_compute_blues.R` performs every step above and writes the phenotype
file, together with the bed-adjustment weights, the days-to-heading regression
and the entry-mean heritability. The bundled example is built that way, so the
chain from field score to model input is itself part of what can be rerun.

## 6. Running it

```bash
Rscript scripts/00_install_dependencies.R          # BGLR, rrBLUP, data.table (+ GAPIT)

Rscript tests/test_metrics.R                       # metric definitions
Rscript tests/test_kernels.R                       # fast and direct kernels agree
Rscript tests/test_no_leakage.R                    # the scan never sees the test records

Rscript data/example/make_example_data.R           # build the hypothetical test data
Rscript run_all.R config/config_example.R          # whole pipeline, a few minutes

Rscript run_all.R                                  # the published analysis
```

Or step by step, each script taking the configuration file as its only argument:

```
scripts/02_qc_and_structure.R   marker filtering cascade, MAF, kinship, PCA, as csv
scripts/03_gwas_full_data.R     descriptive scan over the whole panel (not used for prediction)
scripts/04_run_scenario_I.R     Scenario I
scripts/05_run_scenario_II.R    Scenario II, all marker densities
scripts/06_run_scenario_III.R   Scenario III, all marker densities
scripts/07_summarise_metrics.R  means, SE, Tukey HSD, paired t-tests, gain decomposition
```

Results are appended to `results/metrics_scenario_*.csv` after every replicate,
so an interrupted run resumes where it stopped: replicates already in the file
are skipped. Set `cfg$n_cores > 1` to spread the replicates over cores on
Linux or macOS.

Everything the pipeline produces is a csv file; it draws no figures. The files
are:

| File | One row per |
|---|---|
| `metrics_scenario_{I,II,III}.csv` | scenario x density x scheme x model x replicate, with every metric |
| `predictions_scenario_{I,II,III}.csv` | masked record, with its observed and predicted rAUDPC |
| `markers_scenario_{II,III}.csv` | marker chosen in a replicate, peak markers and the head of the ranking |
| `metrics_summary.csv` | cell, with the mean and standard error over replicates |
| `tests_models.csv` | Tukey HSD comparison between models, with compact letters |
| `tests_scenarios_paired.csv` | paired t-test between two scenarios |
| `gain_decomposition.csv` | scheme x model x density, splitting the Scenario I to II gain |
| `marker_qc_cascade.csv`, `marker_maf.csv`, `kinship_*.csv` | the quality-control record |
| `GWAS_*.csv` | the descriptive scan over the whole panel |

`predictions_scenario_*.csv` is the file to plot from: it holds the observed and
predicted values of every masked record, so any figure the manuscript needs can
be drawn from it in whatever style the journal asks for.

## 7. Configuration

Everything is in `config/config_default.R`. The settings most often changed:

```r
cfg$densities    <- c(500, 1000, 2000, 3000, 5000)  # markers in the relationship matrix
cfg$top_k        <- 10                              # peak markers taken as the GWAS output
cfg$gwas_backend <- "blink"                         # "blink" | "glm_pc" | "none"
cfg$n_rep        <- 100
cfg$schemes      <- c("CV1", "CV2")
cfg$models       <- c("M1", "M2", "M3")
cfg$nIter        <- 12000; cfg$burnIn <- 2000
```

**Association backends.** `blink` reproduces the published scan and needs GAPIT,
which is not on CRAN (`scripts/00_install_dependencies.R` prints the two install
routes). `glm_pc` is a dependency-free scan built into `R/utils_gwas.R`: every
marker tested in a fixed-effect model corrected by three principal components.
It is not the same model as BLINK and will not return the same peak markers, so
use it for checking that the pipeline runs, and for machines where GAPIT cannot
be installed. `none` ranks the markers at random and gives the permutation
control: if a scenario still beats Scenario I with a random ranking, the gain
came from the number of markers and not from the association information.

**MCMC length.** The default is 12,000 iterations with a burn-in of 2,000 and
thinning of 5. The runs behind the paper used 1,000 iterations with a burn-in of
100, which is too short for the variance components of a four-kernel model to be
trusted; anyone reproducing the analysis should use the longer chain and report
it. `BGLR` writes the sampled variance components to the files named by
`saveAt`, which is how the chains can be inspected.

## 8. Run time

The cost is dominated by the eigendecomposition of the record-level kernels and
by the within-fold association scan. For balanced data the kernels are obtained
analytically from the line-level matrices, which replaces an
`n_records³` decomposition by an `n_lines³` one — a factor of 27 with three
environments — and the decomposition is shared by all four models of a
replicate. `tests/test_kernels.R` checks the shortcut against the direct
construction; `cfg$fast_eigen <- FALSE` disables it.

As an order of magnitude, with 1,273 lines, three environments, 100 replicates,
five densities, three models and both schemes, Scenarios II and III each need
6,000 model fits. Budget days rather than hours on one core, and use
`cfg$n_cores`.

## 9. What the repository contains

```
R/              utils_io.R        reading, checking, aligning the input files
                utils_genomics.R  marker QC, VanRaden relationship matrix, PCs
                utils_metrics.R   PCC, RMSE, NDCG@k, bias, random-ranking baseline
                utils_cv.R        CV1 and CV2 partitions
                utils_gwas.R      stage-one BLUEs, BLINK and glm_pc scans
                utils_kernels.R   reaction-norm kernels, BGLR linear predictors
                run_scenario.R    the engine: one replicate, one scenario
                setup.R           configuration, data loading, parallel driver
config/         config_default.R  the published analysis
                config_example.R  the bundled example
scripts/        00-07             install, BLUEs, QC, GWAS, the three scenarios,
                                  summaries
tests/          three checks that run in seconds
data/example/   simulated data in the required format, and its generator
doc/            notes on the statistical model
```

## 10. Reporting results from this code

* Say which backend produced the marker ranking, and that the ranking was
  re-estimated within each training set.
* Give PCC with its standard error over replicates, and state the number of
  replicates.
* Quote NDCG@10 next to the random-ranking baseline.
* The replicates resample one data set, so they are **not** independent: the
  paired *t*-test p-values are anti-conservative and should not be quoted to
  many decimal places. The effect sizes carry the interpretation.
* Report the Scenario I → III → II decomposition rather than the total gain
  alone; the two components have different breeding implications.

## 11. Data availability

The genotype and phenotype files of the study are not redistributed in this
repository. Place them in `data/` under the names in `config/config_default.R`,
or point the configuration at wherever they live. `data/example/` is simulated
and reproduces nothing but the file format and the run.

## 12. Citing

See `CITATION.cff`. Please cite BGLR (Pérez & de los Campos 2014), GAPIT/BLINK
(Huang *et al.* 2019, *GigaScience* 8:giy154; Wang & Zhang 2021,
*Genomics Proteomics Bioinformatics* 19:629-640), rrBLUP (Endelman 2011,
*Plant Genome* 4:250-255) and the reaction norm model (Jarquín *et al.* 2014).

## 13. Licence

MIT, see `LICENSE`.
