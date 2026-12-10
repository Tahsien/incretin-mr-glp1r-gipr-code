"""Stable version of the FinnGen conditional analysis (D2 over-fitted: many signals entering only conditionally).
Rules: a variant may enter only if marginal p < 1e-6 and conditional p < 5e-8; |r| < 0.8 with every selected variant;
residual variance > 0.3; ridge 0.01 on the LD matrix. Then report rs1800437 (a) pairwise-conditioned on each other
gallstone signal and (b) conditioned on the full stable set, with and without the GIPR-region variant rs2302593."""
import os, itertools, numpy as np, pandas as pd, pysam
from scipy.stats import norm
os.environ.setdefault("CURL_CA_BUNDLE", "/root/.ccr/ca-bundle.crt")
RES = "/home/claude/incretin_mr/results_confirmatory"
LD = pysam.TabixFile("https://storage.googleapis.com/finngen-public-data-r12/ld_matrix/finngen_r12_chr19_ld.tsv.gz")
T = "19:45678134:G:C"; LAM = 0.01

d = pd.read_csv("/root/mrdata/meta/regions/K11_CHOLELITH.tsv.gz", sep="\t", dtype={"#CHR": str}).rename(columns={"#CHR": "CHR"})
d = d[(d.CHR == "19") & d.POS.between(45168221, 46183722)].drop_duplicates("SNP")
for c in ["fg_beta", "fg_sebeta"]: d[c] = pd.to_numeric(d[c], errors="coerce")
d = d.dropna(subset=["fg_beta", "fg_sebeta"]); d["z"] = d.fg_beta / d.fg_sebeta; d["p"] = 2 * norm.sf(d.z.abs())
cand = d[(d.p < 1e-6) | (d.SNP == T)].sort_values("p").reset_index(drop=True)
ids = list(cand.SNP); idx = {v: i for i, v in enumerate(ids)}
key = {"chr19_" + "_".join(v.split(":")[1:]): v for v in ids}
R = np.eye(len(ids))
for v in ids:
    p = int(v.split(":")[1])
    for line in LD.fetch("19", p - 1, p):
        _, _, a, b, r, _ = line.split("\t")
        if a in key and b in key: R[idx[key[a]], idx[key[b]]] = float(r)
z = cand.z.values; ti = idx[T]

def cond(j, S):
    if not S: return z[j], 1.0
    RS = R[np.ix_(S, S)] + LAM * np.eye(len(S)); rj = R[j, S]
    a = np.linalg.solve(RS, rj); v = 1 - rj @ a
    return (z[j] - a @ z[S]) / np.sqrt(max(v, 1e-9)), v

S = []
while True:
    best, bp = None, 1
    for j in range(len(z)):
        if j in S or (S and np.max(np.abs(R[j, S])) >= 0.8): continue
        zc, v = cond(j, S)
        if v < 0.3: continue
        pc = 2 * norm.sf(abs(zc))
        if pc < bp: best, bp = j, pc
    if best is None or bp > 5e-8: break
    S.append(best)
sel = cand.loc[S, ["rsid", "POS", "p"]].copy(); sel["r_with_rs1800437"] = R[S, ti]
sel["joint_p"] = [2 * norm.sf(abs(cond(j, [s for s in S if s != j])[0])) for j in S]
print("Stable independent gallstone signals (FinnGen R12, in-sample LD):"); print(sel.to_string(index=False))
print("rs1800437 selected:", ti in S, "| proxy selected (|r|>0.8):", any(abs(R[s, ti]) > 0.8 for s in S))
rows = []
others = [s for s in S if s != ti and abs(R[s, ti]) < 0.8]
for s in others:
    zc, v = cond(ti, [s]); rows.append(dict(conditioned_on=cand.rsid[s] if isinstance(cand.rsid[s], str) else cand.SNP[s], r=R[s, ti], z_cond=zc, p_cond=2 * norm.sf(abs(zc))))
for lab, SS in [("all other stable signals", others), ("all except rs2302593", [s for s in others if cand.rsid[s] != "rs2302593"])]:
    zc, v = cond(ti, SS); rows.append(dict(conditioned_on=lab, r=np.nan, z_cond=zc, p_cond=2 * norm.sf(abs(zc))))
pr = pd.DataFrame(rows); print("\nrs1800437 marginal z =", round(z[ti], 2), "p =", f"{cand.p[ti]:.2e}"); print(pr.round(4).to_string(index=False))
# conditional per-allele effect of rs1800437 on all other signals (b = z * se, se unchanged approximation)
zc, _ = cond(ti, others); se = cand.fg_sebeta[ti]; print(f"Conditional OR ~ {np.exp(zc*se):.4f} (marginal {np.exp(cand.fg_beta[ti]):.4f})")
sel.to_csv(f"{RES}/D3_gallstone_signals_finngen.csv", index=False); pr.to_csv(f"{RES}/D3_rs1800437_conditional.csv", index=False)
