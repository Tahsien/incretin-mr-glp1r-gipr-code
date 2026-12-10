#!/usr/bin/env bash
# Recreate the directory layout the scripts were run with, pointing at this repository's data/ and confirmatory/.
# The scripts are kept exactly as run (for provenance); this links the expected paths instead of editing them.
# Usage (Linux/macOS, may need sudo for /root and /home/claude):  bash setup_paths.sh
set -euo pipefail
REPO="$(cd "$(dirname "$0")" && pwd)"
M=/root/mrdata; P=/home/claude/incretin_mr
mkdir -p $M/meta $M/bmi $M/ldref $M/susie $M/gtex $P $P/incretin_mr
ln -sfn "$REPO/data/regions"            $M/meta/regions
for f in endpoints.txt FinnGen_R12_MVP_UKBB_mapping.tsv finngen_R12_meta_analysis_mapping_with_definitions.tsv; do ln -sf "$REPO/data/meta/$f" $M/meta/$f; done
zcat "$REPO/data/bmi_genomewide/bmi_gws_p5e-8.tsv.gz" > $M/bmi/bmi_gws.tsv
zcat "$REPO/data/ld/gipr_1kg_eur_ld.csv.gz" > $M/ldref/gipr_1kg_eur_ld.csv
ln -sf "$REPO/data/ld/gipr_1kg_eur_ld_variants.tsv" $M/ldref/gipr_ukb_variants.tsv
ln -sf "$REPO/data/ld/gipr_finngen_r12_ld_truncated.csv.gz" $M/susie/gipr_ld.csv.gz
ln -sf "$REPO/data/ld/gipr_finngen_r12_ld_variants.tsv" $M/susie/gipr_variants.tsv
ln -sf "$REPO/data/ld/gipr_variants_pruned.tsv" $M/susie/gipr_variants_pruned.tsv
zcat "$REPO/data/ld/gipr_finngen_r12_ld_pruned_psd.csv.gz" > $M/susie/gipr_ld_pruned.csv
python3 -c "import numpy as np,pandas as pd; np.save('$M/susie/gipr_ld.npy', pd.read_csv('$M/susie/gipr_ld.csv.gz', header=None).values); np.save('$M/ldref/gipr_1kg_eur_ld.npy', pd.read_csv('$M/ldref/gipr_1kg_eur_ld.csv', header=None).values)"
ln -sfn "$REPO/confirmatory"            $P/results_confirmatory
ln -sfn "$REPO/discovery/results"       $P/incretin_mr/results
ln -sfn "$REPO/figures"                 $P/figures
echo "Paths ready. Note: fetch_replication.py, build_ld_*.py and analysis_F*_build.py re-download from public buckets;"
echo "everything downstream runs from the linked data. GTEx subset is in data/gtex (lookup script expects the full files)."
