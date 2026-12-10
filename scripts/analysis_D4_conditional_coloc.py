"""Conditional colocalisation (FinnGen R12, in-sample LD).
The gallstone data are conditioned on the region's other independent gallstone signals that are not in LD with
rs1800437 (|r| < 0.2; from D3), then coloc.abf is rerun against BMI. BMI is left unconditioned: its lead
variants are rs1800437 proxies (r2 > 0.99). Sensitivity: also condition on the regional lead rs8109951 (r = -0.30)."""
import os, numpy as np, pandas as pd, pysam
from scipy.stats import norm
from scipy.special import logsumexp
os.environ.setdefault("CURL_CA_BUNDLE", "/root/.ccr/ca-bundle.crt")
RES = "/home/claude/incretin_mr/results_confirmatory"
LD = pysam.TabixFile("https://storage.googleapis.com/finngen-public-data-r12/ld_matrix/finngen_r12_chr19_ld.tsv.gz")
LAM = 0.01; SDF = 5.21

def region(code):
    d = pd.read_csv(f"/root/mrdata/meta/regions/{code}.tsv.gz", sep="\t", dtype={"#CHR": str}).rename(columns={"#CHR": "CHR"})
    return d[(d.CHR == "19") & d.POS.between(45168221, 46183722)].drop_duplicates("SNP")
g = region("K11_CHOLELITH"); b = region("BMI")
for c in ["fg_beta", "fg_sebeta"]: g[c] = pd.to_numeric(g[c], errors="coerce")
for c in ["FINNGEN_beta", "FINNGEN_sebeta"]: b[c] = pd.to_numeric(b[c], errors="coerce")
m = g[["SNP", "POS", "rsid", "fg_beta", "fg_sebeta"]].merge(b[["SNP", "FINNGEN_beta", "FINNGEN_sebeta"]], on="SNP").dropna()
m = m.reset_index(drop=True); m["z"] = m.fg_beta / m.fg_sebeta
sig = pd.read_csv(f"{RES}/D3_gallstone_signals_finngen.csv")
base = sig[sig.r_with_rs1800437.abs() < 0.2].POS.tolist()

def ld_to(S_ids):
    """r between every merged variant and each conditioning variant"""
    key = {"chr19_" + "_".join(v.split(":")[1:]): i for i, v in enumerate(m.SNP)}
    Rm = np.zeros((len(m), len(S_ids)))
    for k, v in enumerate(S_ids):
        p = int(v.split(":")[1]); Rm[m.index[m.SNP == v][0], k] = 1.0
        for line in LD.fetch("19", p - 1, p):
            _, _, a, bb, r, _ = line.split("\t")
            if a == "chr19_" + "_".join(v.split(":")[1:]) and bb in key: Rm[key[bb], k] = float(r)
    return Rm

def labf(bb, se, W):
    V = se ** 2; z = bb / se; r = W / (W + V); return 0.5 * (np.log(1 - r) + r * z ** 2)
def coloc(l1, l2, p1=1e-4, p2=1e-4, p12=1e-5):
    a, c, s = logsumexp(l1), logsumexp(l2), logsumexp(l1 + l2)
    v = np.array([0, np.log(p1) + a, np.log(p2) + c, np.log(p1) + np.log(p2) + a + c + np.log1p(-np.exp(s - a - c)), np.log(p12) + s])
    return np.exp(v - logsumexp(v))

out = []
for lab, poss in [("Gallstones conditioned on non-GIPR signals (|r|<0.2)", base),
                  ("... plus regional lead rs8109951", base + [45786245]),
                  ("Unconditioned (reference)", [])]:
    S_ids = [m.SNP[m.POS == p].iloc[0] for p in poss if (m.POS == p).any()]
    if S_ids:
        Rm = ld_to(S_ids); iS = [m.index[m.SNP == v][0] for v in S_ids]
        RSS = Rm[iS, :] + LAM * np.eye(len(iS)); A = np.linalg.solve(RSS, Rm.T).T
        v = 1 - np.einsum("ij,ij->i", A, Rm); zc = (m.z.values - A @ m.z.values[iS]) / np.sqrt(np.clip(v, 1e-6, None))
        keep = v > 0.3
    else:
        zc = m.z.values; keep = np.ones(len(m), bool)
    se = m.fg_sebeta.values; bcond = zc * se
    l_g = labf(bcond[keep], se[keep], 0.2 ** 2)
    l_b = labf(m.FINNGEN_beta.values[keep] / SDF, m.FINNGEN_sebeta.values[keep] / SDF, 0.15 ** 2)
    i_t = np.where(m.SNP.values[keep] == "19:45678134:G:C")[0][0]
    for p12 in [1e-5, 5e-6, 5e-5]:
        pp = coloc(l_b, l_g, p12=p12); s = l_b + l_g
        top = m[keep].iloc[int(np.argmax(l_g))]
        out.append(dict(analysis=lab, n_conditioned=len(S_ids), p12=p12, nsnps=int(keep.sum()), **{f"PP.H{i}": pp[i] for i in range(5)},
                        gallstone_top=top.rsid if isinstance(top.rsid, str) else top.SNP, gallstone_top_pos=int(top.POS),
                        rs1800437_cond_p=float(2 * norm.sf(abs(zc[keep][i_t]))),
                        rs1800437_snp_pp_H4=float(np.exp(s[i_t] - logsumexp(s)))))
res = pd.DataFrame(out); res.to_csv(f"{RES}/D4_conditional_coloc.csv", index=False)
pd.set_option("display.width", 250); print(res.round(4).to_string(index=False))
