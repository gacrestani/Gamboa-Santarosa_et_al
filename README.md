# Gamboa-Santarosa et al.: analysis code

R scripts that produce the figures, tables and statistics of

> Gamboa-Santarosa KA, Crestani GA, Moran A, Modha D, Dugo HS, Abdoli M, Burke MK, Shahrestani P.
> Parallel adaptive responses to postponed reproduction increase lifespan and immune defense.

Interactive Manhattan plots: <https://gacrestani.github.io/Gamboa-Santarosa_et_al/>

## Data

| Data | Where |
|---|---|
| SNP count table (`filtered_snps.txt`) | Dryad, <https://doi.org/10.5061/dryad.mcvdnckf5> |
| Raw sequencing reads | NCBI SRA, PRJNA1392952 |
| Phenotype workbooks | `data/phenomics_data/` |
| Candidate lists of Carnes et al. (2015) and Fabian et al. (2018) | `data/external/carnes/`, `data/external/fabian/` |
| FlyBase gene identifier table (release FB2026_01) | `data/external/flybase/` |
| Inversion marker SNPs of Kapun et al. (2014), in dm6 coordinates | `data/external/kapun_et_al_2014/` |

## Setup

1. Clone this repository and download `filtered_snps.txt` from Dryad into `data/`.
2. Restore the R packages. The project uses `renv`:

   ```r
   install.packages("renv")
   renv::restore()
   ```

3. For the GO enrichment (`07_go_enrichment.R`), install Java and place
   `Gowinda-1.12.jar` in `tools/` (<https://sourceforge.net/projects/gowinda/>).
4. For the inversion frequencies (`21_inversion_frequencies.sh`), install
   `samtools` and map the SRA reads to the dm6 reference (one sorted, indexed
   BAM per population in `bams/`).

Run every script from the project root, for example
`Rscript scripts/genomics/01_prepare_snp_tables.R`.

## Phenotypes (`scripts/phenomics/`)

Scripts 01 to 11 each read one assay and fit its model. They write nothing and
are sourced by scripts 12 to 15, which can be run in any order.

| Script | Produces |
|---|---|
| `01_mortality_gen20.R` to `08_desiccation_resistance_gen22.R` | panels and models of generations 20 and 22 |
| `09_mortality_gen12.R` to `11_development_time_gen14.R` | panels and models of generations 12 and 14 |
| `12_multipanel_figures.R` | Figure 2, Supplementary Figures 1 and 2 |
| `04_fecundity_gen20.R` (run directly) | Supplementary Figure 5 |
| `13_fecundity_body_size_ancova.R` | fecundity and body size ANCOVA (console) |
| `14_phenotype_pca.R` | Supplementary Figure 4, `results/tables/phenotype_pca_*.csv` |
| `15_table_s1_phenotype_statistics.R` | Supplementary Table S1 |

## Genomics (`scripts/genomics/`)

Run in numerical order.

| Script | Produces | Notes |
|---|---|---|
| `01_prepare_snp_tables.R` | filtered and scaled SNP tables in `data/processed/` | |
| `02_pca.R` | Figure 3, Supplementary Figure 3 | |
| `03_cmh_tests.R` | `results/cmh/all_cmh.rds` | |
| `04_permutation_null.R` | `results/permutations/permutation_*.tsv` | three runs, see below |
| `05_manhattan_plots.R` | Figure 4, Supplementary Figures 8 and 9 | |
| `06_annotate_snps.R` | candidate SNP and gene tables | |
| `07_go_enrichment.R` | Gowinda GO enrichment | Java; results vary slightly between runs |
| `08_cross_study_enrichment.R` | GO and KEGG enrichment of the three studies, gene overlap | two runs, see below; needs internet |
| `09_cross_study_convergence.R` | term-level overlap among studies | |
| `10_lifespan_immune_genes.R` | candidate genes annotated to lifespan or immune response | |
| `11_manhattan_lifespan_immune.R` | Supplementary Figure 7 | |
| `12_allele_frequency_trajectories.R` | Supplementary Figure 6 | |
| `13_table_s2_candidate_snps.R` to `18_table_s7_shared_terms.R` | Supplementary Tables S2 to S7 | |
| `19_interactive_trajectory_data.R`, `20_interactive_manhattan.R` | the interactive Manhattan plots in `results/interactive_manhattan/` | |
| `21_inversion_frequencies.sh` | inversion frequencies in `results/inversions/` | BAMs and samtools |

Permutation nulls (1000 iterations each, about one minute per iteration; the
three files used in the paper are included in `results/permutations/`):

```bash
Rscript scripts/genomics/04_permutation_null.R

TREATMENT1=B GEN1=01 TREATMENT2=B GEN2=56 \
  OUT_FILE=results/permutations/permutation_BvsB.tsv \
  Rscript scripts/genomics/04_permutation_null.R

TREATMENT1=O GEN1=20 TREATMENT2=B GEN2=56 BASE_SEED=20260430 \
  OUT_FILE=results/permutations/permutation_OvsB.tsv \
  Rscript scripts/genomics/04_permutation_null.R
```

Cross-study enrichment, once per candidate set:

```bash
PRIMARY_SIG=sig_005 Rscript scripts/genomics/08_cross_study_enrichment.R
PRIMARY_SIG=sig_001 Rscript scripts/genomics/08_cross_study_enrichment.R
```

## Outputs included

- `results/figures/`: the figures of the paper, named by their number. Figure 1 is a drawing and has no script.
- `results/supplementary_tables/`: Supplementary Tables S1 to S7 as CSV.
- `results/permutations/`: the three permutation nulls.

## License

MIT, see [LICENSE.txt](LICENSE.txt). The files in `data/external/` belong to
their authors: Carnes et al. (2015, PLoS ONE), Fabian et al. (2018, Evolution
Letters), Kapun et al. (2014, Molecular Ecology) and FlyBase.
