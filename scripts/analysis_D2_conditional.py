"""Analysis D (continued): coloc.abf found PP.H3 ~ 1 (distinct BMI and gallstone variants in the GIPR region).
Because coloc.abf assumes one causal variant per trait, we test directly whether the rs1800437 gallstone
association is independent of the region's other gallstone signals, using FinnGen R12 summary statistics and
in-sample FinnGen R12 LD (520,210 people). Stepwise forward selection on z-scores (COJO-style):
  z_j|S = (z_j - r_jS R_SS^-1 z_S) / sqrt(1 - r_jS R_SS^-1 r_Sj)
Selection threshold p < 5e-8 (sensitivity 1e-5). Candidates: region variants with gallstone p < 1e-4."""
import os, numpy as np, pandas as pd, pysam
from scipy.stats import norm
os.environ.setdefault("CURL_CA_BUNDLE", "/root/.ccr/ca-bundle.crt")
RES = "/home/claude/incretin_mr/results_confirmatory"
LD = pysam.TabixFile("https://storage.googleapis.com/finngen-public-data-r12/ld_matrix/finngen_r12_chr19_ld.tsv.gz")
T = "19:45678134:G:C"

def region(code):
    d = pd.read_csv(f"/root/mrdata/meta/regions/{code}.tsv.gz", sep="\t", dtype={"#CHR": str}).rename(columns={"#CHR": "CHR"})
    return d[(d.CHR == "19") & d.POS.between(45168221, 46183722)].drop_duplicates("SNP")

def ldmat(ids, pos):
    idx = {v: i for i, v in enumerate(ids)}; R = np.eye(len(ids))
    key = {f"chr19_{v.split(':')[1]}_{v.split(':')[2]}_{v.split(':')[3]}": v for v in ids}
    for v in ids:
        p = int(v.split(":")[1])
        for line in LD.fetch("19", p - 1, p):
            c, ps, a, b, r, r2 = line.split("\t")
            if a in key and b in key: R[idx[key[a]], idx[key[b]]] = float(r)
    return R

def stepwise(z, R, names, thr):
    S = []
    while True:
        best, bp = None, 1.0
        for j in range(len(z)):
            if j in S: continue
            zc = cond(z, R, j, S)
            if zc is None: continue
            p = 2 * norm.sf(abs(zc))
            if p < bp: best, bp = j, p
        if best is None or bp > thr: return S
        S.append(best)

def cond(z, R, j, S):
    if not S: return z[j]
    RS = R[np.ix_(S, S)]; rj = R[j, S]
    if np.max(np.abs(rj)) > 0.95: return None  # collinear with a selected variant
    a = np.linalg.solve(RS, rj); v = 1 - rj @ a
    if v < 0.05: return None
    return (z[j] - a @ z[S]) / np.sqrt(v)

out = {}
for code, col, lab in [("K11_CHOLELITH", "fg", "Cholelithiasis"), ("BMI", "FINNGEN", "BMI")]:
    d = region(code); d["b"] = pd.to_numeric(d[f"{col}_beta"], errors="coerce"); d["se"] = pd.to_numeric(d[f"{col}_sebeta"], errors="coerce")
    d = d.dropna(subset=["b", "se"]); d["z"] = d.b / d.se; d["p"] = 2 * norm.sf(d.z.abs())
    cand = d[(d.p < 1e-4) | (d.SNP == T)].sort_values("p").reset_index(drop=True)
    print(lab, "candidates:", len(cand), flush=True)
    R = ldmat(list(cand.SNP), cand.POS)
    z = cand.z.values; ti = int(cand.index[cand.SNP == T][0])
    for thr in [5e-8, 1e-5]:
        S = stepwise(z, R, cand.SNP, thr)
        sel = cand.loc[S, ["SNP", "rsid", "POS", "p"]].copy()
        sel["r_with_rs1800437"] = R[S, ti]
        others = [s for s in S if s != ti and abs(R[s, ti]) < 0.95]
        zc = cond(z, R, ti, others)
        out[(lab, thr)] = dict(selected=sel, rs1800437_marginal_p=float(cand.p[ti]),
                               rs1800437_conditional_p=None if zc is None else float(2 * norm.sf(abs(zc))),
                               rs1800437_in_selected=ti in S or any(abs(R[s, ti]) > 0.8 for s in S))
        print(f"\n== {lab}, selection p < {thr}: {len(S)} independent signals")
        print(sel.to_string(index=False))
        print("rs1800437: marginal p =", cand.p[ti], "| conditional on other signals p =", out[(lab, thr)]["rs1800437_conditional_p"],
              "| selected (or r2>0.64 proxy):", out[(lab, thr)]["rs1800437_in_selected"])
rows = []
for (lab, thr), v in out.items():
    for _, s in v["selected"].iterrows():
        rows.append(dict(trait=lab, threshold=thr, **s.to_dict(), rs1800437_marginal_p=v["rs1800437_marginal_p"],
                         rs1800437_conditional_p=v["rs1800437_conditional_p"], rs1800437_selected=v["rs1800437_in_selected"]))
pd.DataFrame(rows).to_csv(f"{RES}/D2_conditional_finngen.csv", index=False)
