# Input data

The study's own genotype and phenotype files are not redistributed here. A
hypothetical data set of the same shape is in `example/`, so the pipeline can
be run, checked and read as a format specification without them. Place the real
files in this folder under the names given in `config/config_default.R`.

---

## 1. `Pheno_rAUDPC_BLUEs.txt` — the phenotype the models read

**This file holds the ADJUSTED relative area under the disease progress curve,
one value per line per environment.** It is not a raw disease score, and it is
not a plot reading. Everything the field threw at the measurement has already
been taken out of it. What "adjusted" means, in the order the adjustments are
applied by `scripts/01_compute_blues.R`:

1. **Severity.** Each plot is scored on several dates on the double-digit
   Saari-Prescott scale. The first digit `D1` is the height the disease has
   reached on the plant, the second `D2` its severity on the affected leaves,
   and the two combine into a percentage,
   `S = (D1 / 9) × (D2 / 9) × 100`.

2. **AUDPC.** The severities of one plot are integrated over the scoring window
   by the trapezoidal rule,
   `AUDPC = Σ ((S_i + S_i+1) / 2) × (t_i+1 − t_i)`,
   with `t` in days from the first scoring of that environment.

3. **Relative AUDPC.** The AUDPC is divided by the area a plot held at 100 %
   severity for the whole window would reach, `100 × (t_last − t_first)`. This
   is what makes environments whose scoring windows differ in length
   comparable, and it is why the values are **bounded between 0 and 1**, a
   small number meaning a resistant plot.

4. **Bed adjustment.** In the augmented design the test lines are unreplicated,
   so the bed (incomplete block) effect is carried by the repeated check. The
   check value of a bed is the bed effect plus the plot error of that one
   check plot, so a shrunk estimate is subtracted rather than the raw
   difference; the weights are reported in `bed_adjustment.csv`.

5. **Days to heading.** Within each environment the bed-adjusted rAUDPC is
   regressed on days to heading and the residual, recentred on the environment
   mean, is kept. Late lines can otherwise look resistant because the epidemic
   passed before they were susceptible, which is escape rather than
   resistance. The correlation is weak in this material (r between −0.12 and
   −0.21), so this step changes little and should not be described as removing
   escape altogether.

6. **One value per line per environment.** The adjusted plot values are
   averaged within line and environment and the check is dropped.

Format: tab separated, three columns, a header, one record per line per
environment, no missing values.

| Column | Type | Meaning |
|---|---|---|
| `Genotype` | text | line identifier, matching the first column of the genotype file |
| `Environment` | text | environment code, e.g. `E1`, `E2`, `E3` |
| `rAUDPC` | numeric, 0 to 1 | adjusted relative AUDPC; **low = resistant** |

```
Genotype    Environment   rAUDPC
GID000001   E1            0.3301
GID000001   E2            0.4120
GID000001   E3            0.4017
```

Three properties matter downstream and are checked on loading:

* **The scale has a direction.** Low rAUDPC is the desirable phenotype, which
  is why the NDCG ranks candidates by ascending prediction and scores them on
  the gain `1 − rAUDPC`.
* **One record per line per environment.** Duplicates are rejected; the models
  assume one adjusted value per cell, and the heritability formula divides by
  the number of environments on that basis.
* **Balance.** When every line appears in every environment, the analytic
  kernel shortcut is used. Unbalanced data still run, more slowly.

If a line is missing in one environment, leave the record out rather than
filling it with a mean or a zero.

## 2. `Genotype_matched_cleaned.txt` — the marker matrix

Tab separated, lines in rows, markers in columns. The first column is the line
identifier and must use the same names as the phenotype file. Marker calls are
counts of one allele: `0`, `1` or `2`, with `NA` for a missing call. Wheat
breeding lines are near-homozygous, so most calls are 0 or 2.

```
Taxa         1A_1158042   1A_1158055   1A_1238114
GID8776485   2            2            0
GID8776489   2            0            2
```

Call rate, minor allele frequency and monomorphic filters are applied by the
pipeline, not expected of the file, and the cascade is written to
`results/marker_qc_cascade.csv`. Remaining missing calls are mean-imputed per
marker.

## 3. `SNP_map_matched.txt` — the marker map

Tab separated, three columns. Marker names must match the column names of the
genotype file. Chromosomes may be text (`1A`, `3B`); they are converted where
a tool needs numbers.

```
SNP          Chromosome   Position
1A_1158042   1A           1158042
```

## 4. Starting from raw field scores instead

If plot-level scores are what you have, `scripts/01_compute_blues.R` produces
the phenotype file from them:

```bash
Rscript scripts/01_compute_blues.R data/raw_disease_scores.csv results
```

Expected columns, one row per plot and scoring date:

| Column | Meaning |
|---|---|
| `Environment` | environment code |
| `Genotype` | line identifier; the repeated check carries its own name |
| `Bed` | bed, i.e. the incomplete block of the augmented design |
| `Plot` | plot number within the bed |
| `Date` | scoring date (`yyyy-mm-dd`) or days after sowing |
| `D1`, `D2` | double-digit Saari-Prescott score, or a single `Severity` column in percent |
| `DTHD` | days to heading of the plot, repeated on each of its rows |

The script writes `Pheno_rAUDPC_BLUEs.txt` together with
`plot_level_rAUDPC.csv`, `bed_adjustment.csv`, `dthd_regression.csv` and
`heritability.csv`, which are the tables to quote in a Methods section.

## 5. The bundled example

`example/` is simulated. Rebuild it with:

```bash
Rscript data/example/make_example_data.R
```

which writes the raw scores, runs stage one on them and leaves the adjusted
phenotype file next to the genotypes and the map:

| File | Content |
|---|---|
| `raw_disease_scores_example.csv` | 200 lines + a repeated check, 9 beds, 4 scoring dates, 3 environments |
| `pheno_example.txt` | the adjusted rAUDPC produced from that raw file by `scripts/01_compute_blues.R` |
| `geno_example.txt` | 200 lines × 1,200 markers |
| `map_example.txt` | the map for those markers |
| `truth_line_values.csv`, `true_qtl.csv` | the simulated line values and causal markers |
| `stage_one/` | everything stage one wrote on the way |

The simulation is tuned so that the finished phenotype behaves like the real
trial: entry-mean heritability near 0.36, environment means near 0.34, 0.39 and
0.41, weak correlations between environments, and a weak negative correlation
with days to heading. A real data set has nothing like `truth_line_values.csv`;
it is there so you can see how much of the signal each step recovers.
