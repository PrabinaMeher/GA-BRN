# The statistical model

## Stage one: from plot scores to the analysis phenotype

Disease severity is recorded on the double-digit Saari-Prescott scale on several
dates and converted to a percentage, `S = (D1/9) x (D2/9) x 100`. The area under
the disease progress curve is the trapezoidal integral over the scoring window,

    AUDPC = sum_i ( (S_i + S_{i+1}) / 2 ) * (t_{i+1} - t_i)

and the relative AUDPC divides it by the area a plot at 100 % severity
throughout the same window would reach, which makes windows of different length
comparable. In the augmented design the test lines are unreplicated, so the bed
effect has to be carried by the repeated check, present in every bed. The check
value of a bed is the bed effect plus the plot error of that single check plot,
and the two cannot be separated when the check appears once per bed, so what is
subtracted is a shrunk estimate

    bed effect = w (check of the bed - mean of the checks),
    w = var(bed) / ( var(bed) + var(plot error) )

with var(plot error) bounded above by the variance of the test plots within a
bed. When the checks carry no usable bed signal, w falls to zero and nothing is
subtracted, which is the right answer: subtracting a raw check deviation would
then add the check's plot error to every line in the bed. The weights are
written to `bed_adjustment.csv` and belong in the Methods. Finally rAUDPC is regressed on days to heading within each
environment and the residual, recentred on the environment mean, is kept: late
lines can otherwise look resistant through escape rather than resistance. The
correlation between rAUDPC and days to heading in this material was weak
(r between -0.12 and -0.21), so this adjustment removes only a small part of the
variation and should be described as such.

## Entry-mean heritability

    y = mu + Environment (fixed) + Genotype (random) + e
    H2 = sigma2_G / ( sigma2_G + sigma2_e / n_env )

Genotype x Environment is deliberately not fitted: with one plot per line per
environment the interaction is completely confounded with the residual, so
`sigma2_e` already contains it and `H2` is a line-mean repeatability, not a
plot-basis heritability.

## Stage two: the Bayesian reaction norm

With `n` records, `Z_g` and `Z_e` the incidence matrices of lines and
environments, and `G` a VanRaden additive genomic relationship matrix:

    y = 1 mu + Z_e b_E + [X_sig b_sig] + a + aE + aa + e

    a  ~ N(0, K_G  sigma2_a ),   K_G  = Z_g G Z_g'
    aE ~ N(0, K_GE sigma2_aE),   K_GE = K_G o (Z_e Z_e')
    aa ~ N(0, K_GG sigma2_aa),   K_GG = Z_g (G o G) Z_g'
    e  ~ N(0, I sigma2_e)

`o` is the Hadamard product. Environments are fixed. The term in brackets is
present only in Scenario II, where the peak markers receive unshrunk fixed
effects. Each kernel is fitted as an RKHS term in BGLR with a scaled inverse
chi-square prior on its variance; the three models of the paper add the terms in
the order `a` (M1), `aE` (M2), `aa` (M3).

The `K_GE` kernel is the reaction norm: because it is the Hadamard product of
the genomic kernel with the environment-identity kernel, it is block diagonal by
environment, which is exactly the statement that the additive deviation of a
line is allowed to differ between environments while the correlation of those
deviations follows genomic relatedness.

## Why the association scan goes inside the fold

Scenarios II and III choose which markers enter the model from a scan of the
trait. If the scan is run once on all lines, the phenotypes of the lines that
are later predicted have already influenced that choice, and the
cross-validation no longer estimates how the model would perform on lines whose
phenotypes are unknown. Re-running the scan inside each training set removes
that dependence under CV1 completely, and under CV2 to the extent that sparse
testing allows (a test record's line still contributes its records from the
other environments, which is a property of the design, not of the code).

The permutation control is `cfg$gwas_backend <- "none"`, which ranks the markers
at random while keeping everything else identical. The difference between
Scenario III with a real ranking and Scenario III with a random ranking of the
same size is the part of the gain that the association information is actually
responsible for.
