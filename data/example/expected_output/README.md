# Expected output of the bundled example

Produced by

```bash
Rscript data/example/make_example_data.R      # raw field scores, then stage one
Rscript run_all.R config/config_example.R     # QC, GWAS, the three scenarios
```

on R 4.5.3 with BGLR 1.1.4, in about four minutes on one core. Everything is
csv; the pipeline draws no figures.

## What stage one should produce

`heritability.csv` should give an entry-mean heritability near 0.35, which is
what the simulation was tuned to; `dthd_regression.csv` should show weak
negative correlations with days to heading; `bed_adjustment.csv` reports the
shrinkage weight applied to the check. With a single check plot per bed those
weights come out near zero in this example, which is the honest answer: one
check plot carries too much of its own error to localise the bed effect. The
generator prints how much of the simulated line value stage one recovered, and
the ceiling for that is the square root of the heritability, not one.

## What the prediction step should show

Two things hold on any machine, because they are properties of the design
rather than of the sampler. Both are read from the **within-environment**
columns (`PCC_withinEnv_mean`), not the pooled ones:

* Under CV1, Scenario III at a low marker density beats Scenario I with the
  same model. The relationship matrix has been enriched for markers the scan
  associated with the trait, and the test lines took no part in that scan, so
  the difference is a real one.
* Scenario II differs from Scenario III only by moving the ten peak markers out
  of the relationship matrix and into unshrunk fixed effects, and the gap
  between them is small. `gain_decomposition.csv` is where that is quantified.

Compare `PCC_pooled_mean` with `PCC_withinEnv_mean` in `metrics_summary.csv`
before quoting either. The pooled value is markedly larger, because the three
environments differ in mean disease pressure and predicting those means alone
already correlates with the data. The within-environment value is the one that
says whether the model separates lines.

Treat these files as a sanity check, not as a fixture: the Gibbs sampler is
seeded inside BGLR, so the numbers move a little between runs and between
package versions.
