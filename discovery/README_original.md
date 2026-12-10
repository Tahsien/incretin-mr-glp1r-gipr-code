# Incretin drug-target MR pipeline

**Study:** Genetically proxied GLP1R and GIPR agonism and pharmacovigilance safety signals of incretin drugs: a drug-target Mendelian randomisation and colocalisation study.
**Author:** Dr Tahsien Al-Quraishi
**Status:** written 7 Nov 2026, not yet run. Every value marked `VERIFY` in `config.R` must be checked first.

## Before the first run (about 1 hour)

1. Install R (4.3 or later) and RStudio.
2. Get a free OpenGWAS token at https://api.opengwas.io. Add this line to `~/.Renviron`, then restart R:
   `OPENGWAS_JWT=your_token_here`
3. Check the `VERIFY` items in `config.R`:
   - GLP1R and GIPR coordinates (GRCh37) and Ensembl IDs.
   - OpenGWAS IDs for BMI, HbA1c and type 2 diabetes (search at https://gwas.mrcieu.ac.uk).
   - **FinnGen endpoint codes** for each outcome, and their case counts, at https://risteys.finngen.fi. The codes in `config.R` are placeholders. Many will be wrong.
   - The FinnGen release and download URL pattern.
4. Pre-register the analysis plan on OSF before step 3.

## Run

Open the folder in RStudio and run `source("run_all.R")`, or run the scripts one at a time:

| Script | What it does | Output |
| --- | --- | --- |
| `R/00_setup.R` | Installs packages, checks the token | — |
| `R/01_instruments.R` | Builds eQTL, BMI- and HbA1c-anchored instruments for GLP1R and GIPR; positive control on T2D | `results/instruments.csv`, `positive_controls.csv` |
| `R/02_outcomes_finngen.R` | Downloads FinnGen files, keeps cis SNPs only | `data/finngen_*_cis.tsv.gz`, `outcome_counts.csv` |
| `R/03_mr.R` | IVW, LD-corrected IVW, Egger, weighted median, heterogeneity, FDR, GLP1R vs GIPR contrast | `mr_main.csv`, `mr_contrast.csv` |
| `R/04_coloc.R` | coloc.abf for every gene × outcome | `coloc.csv` |
| `R/05_grade_and_figures.R` | Evidence grades and the forest plot | `evidence_grades.csv`, `figures/fig2_forest.*` |

Step 2 downloads about 0.5–1 GB per outcome. Expect 1–2 hours for the full panel on a good connection.

## Direction of effects

- **eQTL instruments:** per SD higher receptor expression (agonist-like).
- **BMI and HbA1c instruments:** per unit *lower* BMI or HbA1c through the gene (agonist-like); signs are flipped in step 1.
- **GIPR caveat:** both GIPR agonists and antagonists lower weight in trials, so interpret GIPR signs against the biomarker anchor, not as "agonism" alone.

## Not built yet

- UK Biobank / consortium replication (add OpenGWAS outcome IDs and rerun step 3).
- MR-PRESSO, Steiger filtering and multivariable MR adjusting for BMI.
- GTEx tissue instruments (pancreas, stomach, hypothalamus), coloc-SuSiE.
- Triangulation figure linking MR to the FAERS results.

## Limitation to state in the paper

Germline variants model small, lifelong changes in receptor tone. They do not model high-dose drugs or the biased signalling of small molecules such as orforglipron. Results test target-mediated plausibility, not drug-specific effects.
