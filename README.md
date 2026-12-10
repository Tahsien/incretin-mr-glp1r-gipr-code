# Incretin receptor genetics and pharmacovigilance signals for GLP-1 receptor agonists

Analysis code and summary results for:

> Al-Quraishi T. *Incretin receptor genetics and pharmacovigilance signals for GLP-1 receptor agonists: an exploratory Mendelian randomisation study.* Manuscript under review at *Diabetes, Obesity and Metabolism*.

Analysis plan: Open Science Framework, https://osf.io/dh2mk.

## What is here
| Folder | Contents |
|---|---|
| `discovery/` | FinnGen R13 discovery analysis (R scripts and result tables) |
| `scripts/` | Python and R code for replication, scaled cis-instrument MR, BMI mediation, colocalisation, fine-mapping, conditional analysis, openFDA queries and figures (`r1_*` files were added in revision) |
| `confirmatory/` | Summary results of the confirmatory analyses (CSV) |
| `revision1/results/` | Summary results added in revision: separate DPP-4/SGLT2 inhibitor comparators (R4), split-sample cis MR (R5), dense-window coloc/SuSiE (R6), conditional analysis (R7), signal classification (R8), mediation sensitivity (R10), GWAS Catalog LD (R11), NAION cut-offs (R12) |
| `revision1/faers/` | openFDA counts and query definitions |
| `figures/` | Manuscript figures |

## Data sources (all public)
- FinnGen R13 summary statistics and the FinnGen R12 cross-biobank meta-analysis (per-cohort UK Biobank and MVP columns): https://www.finngen.fi/en/access_results
- gnomAD v3.1.2 HGDP + 1000 Genomes callset (LD reference)
- GTEx v8 significant variant–gene pairs
- openFDA drug adverse event API: https://open.fda.gov/apis/drug/event/

Raw summary statistics are not redistributed; scripts read them from the public buckets. Some scripts contain absolute paths from the analysis environment (`/root/mrdata`, `/home/claude/...`); `setup_paths.sh` and `ENVIRONMENT.md` describe the layout.

## Software
R 4.3.3 (MendelianRandomization 0.10.0, coloc 5.2.3, susieR 0.14.2); Python 3.13 (`requirements.txt`). Random seed 20261107.

## Licence
Code: MIT licence. Summary results: CC BY 4.0.
