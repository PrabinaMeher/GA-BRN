# Expected output of the bundled example

Produced by

```bash
Rscript data/example/make_example_data.R      # raw field scores, then stage one
Rscript run_all.R config/config_example.R     # QC, GWAS, the three scenarios
```

on R 4.5.3 with BGLR 1.1.4, in about five minutes on one core.

Use these files to check that a fresh installation behaves sensibly, not to
check equality digit by digit: the Gibbs sampler is seeded inside BGLR, so the
numbers move a little between runs and between package versions.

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
columns (`PCC_withinEnv_mean`):

* In Scenarios I and III under CV1 the `Line` model has a within-environment
  predictive ability of about zero. It carries no marker information and the
  test lines were never observed, so it cannot tell them apart. A clearly
  non-zero value there means the partition is leaking.
* In Scenario II under CV1 the `Line` model does better, because the peak
  markers enter it as fixed effects. That difference is the cleanest signal
  that the fixed-effect block is wired up correctly.

Note the contrast with `PCC_pooled_mean`, which is around 0.3 for the same
model. Pooling the three environments lets a model that predicts nothing but
the environment means score well, because the environments differ in mean
disease pressure. That is why both columns are reported, and why the
within-environment figure is the one to quote when the question is whether the
model separates lines.
