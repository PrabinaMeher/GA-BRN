# Expected output of the bundled example

Produced by

```bash
Rscript data/example/make_example_data.R
Rscript run_all.R config/config_example.R
```

on R 4.5.3 with BGLR 1.1.4, in about five minutes on one core.

Use these files to check that a fresh installation behaves sensibly, not to
check equality digit by digit: the Gibbs sampler is seeded inside BGLR, so the
numbers move a little between runs and between package versions. Two features
should hold on any machine, because they are properties of the design rather
than of the sampler:

* In Scenario I under CV1 the `Line` model has a predictive ability of about
  zero. It has no marker information and the test lines were never observed, so
  it cannot predict them. A clearly non-zero value there means the partition is
  leaking.
* In Scenario II under CV1 the `Line` model predicts well, because the ten peak
  markers enter it as fixed effects. That difference is the cleanest signal
  that the fixed-effect block is wired up correctly.
