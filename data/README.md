# Input data

The study's genotype and phenotype files are not redistributed here. Place them
in this folder under the names given in `config/config_default.R`:

| File | Content |
|---|---|
| `Pheno_rAUDPC_BLUEs.txt` | `Genotype`, `Environment`, `rAUDPC`; one record per line per environment |
| `Genotype_matched_cleaned.txt` | `Taxa` plus one column per marker, coded 0/1/2 |
| `SNP_map_matched.txt` | `SNP`, `Chromosome`, `Position` |

`example/` holds a simulated data set of 200 lines, 1,200 markers and three
environments in exactly that format. It is there so the pipeline can be run and
checked without the study data; its results reproduce nothing but the mechanics.
Rebuild it with:

```bash
Rscript data/example/make_example_data.R
```

`example/true_qtl.csv` lists the simulated causal markers, which makes the
example useful for checking that the within-fold scan recovers the markers it
should.
