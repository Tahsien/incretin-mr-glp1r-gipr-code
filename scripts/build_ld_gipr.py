"""Build the FinnGen R12 in-sample LD matrix for coloc-SuSiE in the GIPR region (FinnGen R12 summary statistics).
Variants: SNVs and indels with MAF >= 1% in FinnGen, 45.43-45.93 Mb (GRCh38), present for both BMI and gallstones,
with p < 0.01 for either trait (plus rs1800437). Pairs absent from the LD file (r2 < 0.01) are set to 0."""
import os, numpy as np, pandas as pd, pysam
from scipy.stats import norm
os.environ.setdefault("CURL_CA_BUNDLE", "/root/.ccr/ca-bundle.crt")
OUT = "/root/mrdata/susie"; os.makedirs(OUT, exist_ok=True)
LD = pysam.TabixFile("https://storage.googleapis.com/finngen-public-data-r12/ld_matrix/finngen_r12_chr19_ld.tsv.gz")
def region(code):
    d = pd.read_csv(f"/root/mrdata/meta/regions/{code}.tsv.gz", sep="\t", dtype={"#CHR": str}).rename(columns={"#CHR": "CHR"})
    return d[(d.CHR == "19") & d.POS.between(45430000, 45930000)].drop_duplicates("SNP")
g, b = region("K11_CHOLELITH"), region("BMI")
g = g[["SNP", "POS", "rsid", "fg_beta", "fg_sebeta", "fg_af_alt"]]
b = b[["SNP", "FINNGEN_beta", "FINNGEN_sebeta", "FINNGEN_af_alt"]]
m = g.merge(b, on="SNP")
for c in m.columns[3:]: m[c] = pd.to_numeric(m[c], errors="coerce")
m = m.dropna(); m = m[(m.fg_af_alt.between(0.01, 0.99))]
m["p_g"] = 2 * norm.sf((m.fg_beta / m.fg_sebeta).abs()); m["p_b"] = 2 * norm.sf((m.FINNGEN_beta / m.FINNGEN_sebeta).abs())
m = m[(m.p_g < 0.01) | (m.p_b < 0.01) | (m.SNP == "19:45678134:G:C")].sort_values("POS").reset_index(drop=True)
print("variants:", len(m), flush=True)
key = {"chr19_" + "_".join(v.split(":")[1:]): i for i, v in enumerate(m.SNP)}
R = np.eye(len(m))
for i, v in enumerate(m.SNP):
    p = int(v.split(":")[1]); me = "chr19_" + "_".join(v.split(":")[1:])
    for line in LD.fetch("19", p - 1, p):
        _, _, a, bb, r, _ = line.split("\t")
        if a == me and bb in key: R[i, key[bb]] = float(r)
    if i % 200 == 0: print(i, flush=True)
R = (R + R.T) / 2
m.to_csv(f"{OUT}/gipr_variants.tsv", sep="\t", index=False); np.save(f"{OUT}/gipr_ld.npy", R)
pd.DataFrame(R).to_csv(f"{OUT}/gipr_ld.csv.gz", index=False, header=False)
print("done", R.shape, "min eig", np.linalg.eigvalsh(R).min())
