# Result tables

Narrative and interpretation: `../RESULTS.md`. Plan: `../docs/OSF_preregistration_incretin_MR.pdf`.

| File | Analysis | Key content |
|---|---|---|
| `A_replication.csv` | A. Replication | Per-allele OR for each gene × outcome in FinnGen R13 (discovery), UKB, MVP EUR, replication meta and 3-cohort meta; `replicates_ukb` flag |
| `B_scaled_wald.csv` | B. Scaled estimates | Wald ratios per unit lower T2D log-odds (GLP1R) / per SD lower BMI (GIPR) |
| `C_bmi_mediation.csv`, `R_C_bmi_mediation.csv` | C. BMI mediation | Genome-wide BMI→gallstone MR, proportion mediated, BMI-adjusted GIPR OR (Python and R) |
| `C_instruments_*.csv`, `C_meta.json` | C | Harmonised BMI instruments per cohort pair |
| `D_coloc_gipr.csv`, `R_D_coloc_abf.csv` | D. coloc.abf | PP.H0–H4, GIPR region (Python and R coloc) |
| `D2_*`, `D3_*`, `D4_*` | D. Conditional analyses | FinnGen-LD conditional analyses (D2 and D4 unstable, superseded) |
| `R_D_susie_*`, `R_D_coloc_susie.csv` | D. First SuSiE attempt | Truncated FinnGen LD; diagnostic s = 0.58, not interpretable |
| `R_D_susie1kg_*`, `R_D_coloc_susie_1kg.csv` | **D. Final coloc-SuSiE** | Complete 1000 Genomes EUR LD; s = 0.013; GIPR BMI vs gallstones PP.H3 = 0.99 |
| `E_contrast.csv` | E. GLP1R vs GIPR | Difference in log-OR, z-test, BH q |
| `F_*.csv` | F. Secondary cis instruments | First version (FinnGen/UKB outcomes) |
| `F2_*.csv` | **F2. Scaled cis instruments, 3 cohorts** | Per-cohort IVW/WM/Egger and fixed-effect meta (drug direction) |
| `G_triangulation.csv` | G. FAERS (first pass) | Published RORs, 7 outcomes (superseded) |
| `G2_faers_triangulation.csv`, `faers_*.json` | **G2. FAERS triangulation** | openFDA RORs for all 20 outcomes (class + tirzepatide) vs genetic estimates |
| `H_multiancestry.csv` | **H. Multi-ancestry** | MVP AFR and HIS ORs, non-European and trans-ancestry meta |
| `GTEx_lookup.csv` | GTEx v8 | GLP1R eQTL direction vs T2D, pancreas and stomach |
| `MDOR.csv` | Power | Minimum detectable OR (80% power) per gene × outcome |
| `_fetch_log.tsv` | Data | Source file for each endpoint |

Bold rows are the final versions reported in the paper.
