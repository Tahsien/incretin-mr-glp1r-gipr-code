"""Fetch GLP1R/GIPR cis windows (GRCh38, +/-500 kb) from FinnGen R12 meta-analysis buckets.
Prefers the MVP+UKBB file (per-cohort columns for FinnGen R12, UKBB, MVP); falls back to the UKBB-only file."""
import csv, gzip, os, sys, pysam
os.environ.setdefault("CURL_CA_BUNDLE", "/root/.ccr/ca-bundle.crt")
M = "/root/mrdata/meta"; OUT = os.path.join(M, "regions"); os.makedirs(OUT, exist_ok=True)
REG = {"GLP1R": ("6", 38548781, 39591303), "GIPR": ("19", 45168221, 46183722)}
B = "https://storage.googleapis.com/finngen-public-data-r12/meta_analysis/"
mv = {r["fg_phenotype"] for r in csv.DictReader(open(f"{M}/FinnGen_R12_MVP_UKBB_mapping.tsv"), delimiter="\t")}
uk = {r["fg_phenotype"] for r in csv.DictReader(open(f"{M}/finngen_R12_meta_analysis_mapping_with_definitions.tsv"), delimiter="\t")}
ends = [l.strip() for l in open(f"{M}/endpoints.txt") if l.strip()] + ["BMI"]
log = []
for e in ends:
    if e in mv: url, src = f"{B}mvp_ukbb/summary_stats/{e}_meta_out.tsv.gz", "mvp_ukbb"
    elif e in uk: url, src = f"{B}ukbb/summary_stats/finngen_R12_{e}_meta_out.tsv.gz", "ukbb"
    else: log.append((e, "none", 0)); continue
    f = pysam.TabixFile(url); hdr = f.header[-1] if f.header else None
    n = 0
    with gzip.open(f"{OUT}/{e}.tsv.gz", "wt") as o:
        o.write((hdr or "") + "\n")
        for g, (c, a, b) in REG.items():
            for r in f.fetch(c, a, b): o.write(r + "\n"); n += 1
    log.append((e, src, n)); print(e, src, n, flush=True)
with open(f"{OUT}/_fetch_log.tsv", "w") as o:
    o.write("code\tsource\tn_rows\n"); [o.write(f"{a}\t{b}\t{c}\n") for a, b, c in log]
