"""Repair the truncated FinnGen LD matrix for SuSiE: (1) keep one variant per |r| > 0.98 cluster (rs1800437 kept
as its cluster's representative, otherwise the strongest gallstone z); (2) nearest positive semi-definite correlation
matrix by eigenvalue clipping (floor 1e-4) and rescaling to unit diagonal."""
import numpy as np, pandas as pd
R = np.load("/root/mrdata/susie/gipr_ld.npy"); v = pd.read_csv("/root/mrdata/susie/gipr_variants.tsv", sep="\t")
zg = (v.fg_beta / v.fg_sebeta).abs().values
order = sorted(range(len(v)), key=lambda i: (v.SNP[i] != "19:45678134:G:C", -zg[i]))
keep, gone = [], set()
for i in order:
    if i in gone: continue
    keep.append(i); gone |= set(np.where(np.abs(R[i]) > 0.98)[0])
keep = sorted(keep); Rk = R[np.ix_(keep, keep)]
w, V = np.linalg.eigh(Rk); print("kept", len(keep), "of", len(v), "| min eig before", round(w.min(), 3))
w = np.clip(w, 1e-4, None); Rp = V @ np.diag(w) @ V.T; d = np.sqrt(np.diag(Rp)); Rp = Rp / np.outer(d, d)
print("max |change|", round(np.abs(Rp - Rk).max(), 3), "| min eig after", round(np.linalg.eigvalsh(Rp).min(), 5))
v.iloc[keep].to_csv("/root/mrdata/susie/gipr_variants_pruned.tsv", sep="\t", index=False)
pd.DataFrame(Rp).to_csv("/root/mrdata/susie/gipr_ld_pruned.csv", index=False, header=False)
