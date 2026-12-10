"""Confirmatory analysis D: colocalisation in the GIPR region (+/-500 kb, GRCh38) for the one outcome with q < 0.05.
coloc.abf (Giambartolomei 2014) re-implemented with the same defaults as the R package:
Wakefield ABF, prior SD 0.15 for a quantitative trait in SD units and 0.2 for log-odds.
Priors p1 = p2 = 1e-4, p12 = 1e-5, with sensitivity p12 = 5e-6 and 5e-5.
Trait pairs are within a cohort (shared sample is allowed in coloc.abf)."""
import gzip, math, numpy as np, pandas as pd
from scipy.special import logsumexp
R = "/root/mrdata/meta/regions"; RES = "/home/claude/incretin_mr/results_confirmatory"
SD = {"FINNGEN": 5.21, "UKBB": 4.62}

def load(code, chrom="19", lo=45168221, hi=46183722):
    d = pd.read_csv(f"{R}/{code}.tsv.gz", sep="\t", dtype={"#CHR": str}).rename(columns={"#CHR": "CHR"})
    d = d[(d.CHR == chrom) & d.POS.between(lo, hi)]
    return d.drop_duplicates("SNP")

def labf(b, se, W):
    V = se ** 2; z = b / se; r = W / (W + V)
    return 0.5 * (np.log(1 - r) + r * z ** 2)

def coloc(l1, l2, p1=1e-4, p2=1e-4, p12=1e-5):
    s = l1 + l2
    lH0 = 0.0; lH1 = math.log(p1) + logsumexp(l1); lH2 = math.log(p2) + logsumexp(l2)
    a, b = logsumexp(l1), logsumexp(l2)
    lH3 = math.log(p1) + math.log(p2) + (a + b + np.log1p(-np.exp(logsumexp(s) - a - b)) if logsumexp(s) < a + b else -np.inf)
    lH4 = math.log(p12) + logsumexp(s)
    v = np.array([lH0, lH1, lH2, lH3, lH4]); pp = np.exp(v - logsumexp(v))
    return pp, s

bmi = load("BMI"); gall = load("K11_CHOLELITH"); obes = load("E4_OBESITY"); t2d = load("T2D")
out = []
def run(label, d1, c1, quant1, d2, c2, quant2, sd1=None, sd2=None):
    k = ["CHR", "POS", "REF", "ALT"]
    m = d1.rename(columns={c: c + "_1" for c in d1.columns if c not in k}).merge(
        d2.rename(columns={c: c + "_2" for c in d2.columns if c not in k}), on=k)
    def col(dd, c, sfx):
        b, s = pd.to_numeric(dd[f"{c}_beta{sfx}"], errors="coerce"), pd.to_numeric(dd[f"{c}_sebeta{sfx}"], errors="coerce")
        return b, s
    b1, s1 = col(m, c1, "_1"); b2, s2 = col(m, c2, "_2")
    ok = b1.notna() & s1.notna() & b2.notna() & s2.notna() & (s1 > 0) & (s2 > 0)
    m, b1, s1, b2, s2 = m[ok], b1[ok], s1[ok], b2[ok], s2[ok]
    if sd1: b1, s1 = b1 / sd1, s1 / sd1
    if sd2: b2, s2 = b2 / sd2, s2 / sd2
    l1 = labf(b1.values, s1.values, 0.15 ** 2 if quant1 else 0.2 ** 2)
    l2 = labf(b2.values, s2.values, 0.15 ** 2 if quant2 else 0.2 ** 2)
    for p12 in [1e-5, 5e-6, 5e-5]:
        pp, s = coloc(l1, l2, p12=p12)
        top = m.iloc[int(np.argmax(s))]
        out.append(dict(pair=label, p12=p12, nsnps=len(m), **{f"PP.H{i}": pp[i] for i in range(5)},
                        top_snp=top.get("rsid_1", top.get("SNP_1")), top_pos=int(top.POS),
                        top_snp_pp=float(np.exp(s.max() - logsumexp(s)))))
# BMI (quantitative, kg/m2 -> SD) vs gallstones, within cohort
run("UKB: BMI vs cholelithiasis", bmi, "UKBB", True, gall, "ukbb", False, sd1=SD["UKBB"])
run("FinnGen R12: BMI vs cholelithiasis", bmi, "FINNGEN", True, gall, "fg", False, sd1=SD["FINNGEN"])
run("UKB: obesity vs cholelithiasis", obes, "ukbb", False, gall, "ukbb", False)
run("FinnGen R12: obesity vs cholelithiasis", obes, "fg", False, gall, "fg", False)
run("MVP EUR: obesity vs cholelithiasis", obes, "MVP_EUR", False, gall, "MVP_EUR", False)
res = pd.DataFrame(out); res.to_csv(f"{RES}/D_coloc_gipr.csv", index=False)
pd.set_option("display.width", 250)
print(res.round(4).to_string(index=False))
# where does rs1800437 sit relative to the lead gallstone variant in each cohort?
for c in ["ukbb", "fg", "MVP_EUR"]:
    g = gall.copy(); g["p"] = pd.to_numeric(g[f"{c}_pval"], errors="coerce"); g = g.sort_values("p")
    v = g[g.POS == 45678134][["POS", "p"]]
    print(c, "lead:", g.iloc[0][["rsid", "POS", "p"]].to_dict(), "| rs1800437 p:", v.p.values, "rank:", int((g.p < v.p.values[0]).sum()) + 1)
