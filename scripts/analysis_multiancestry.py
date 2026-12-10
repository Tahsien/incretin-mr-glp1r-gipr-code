"""Multi-ancestry replication: per-allele ORs of GLP1R rs10305492 (A) and GIPR rs1800437 (C) in MVP African (AFR) and
Hispanic (HIS) ancestry, from the FinnGen R12 + MVP + UKBB meta-analysis files (per-cohort columns). Fixed-effect
trans-ancestry meta over FinnGen R13, UKB, MVP EUR, MVP AFR, MVP HIS. Allele frequency reported per ancestry."""
import gzip, math, numpy as np, pandas as pd
from scipy.stats import norm
R = "/root/mrdata/meta/regions"; RES = "/home/claude/incretin_mr/results_confirmatory"
a = pd.read_csv(f"{RES}/A_replication.csv")
VAR = {"GLP1R": ("6", 39079018, "G", "A"), "GIPR": ("19", 45678134, "G", "C")}
def row(code, g):
    c, p, r_, al = VAR[g]
    try: fh = gzip.open(f"{R}/{code}.tsv.gz", "rt")
    except FileNotFoundError: return None
    h = fh.readline().lstrip("#").rstrip("\n").split("\t")
    for l in fh:
        x = l.rstrip("\n").split("\t")
        if x[0] == c and int(x[1]) == p and x[3] == al: return dict(zip(h, x))
def f(x):
    try: return float(x)
    except: return np.nan
out = []
for _, r in a.iterrows():
    d = row(r.code, r.gene) or {}
    rec = r[["gene", "code", "outcome", "is_control", "b_fg13", "se_fg13", "b_ukb", "se_ukb", "b_mvp", "se_mvp"]].to_dict()
    for anc in ["AFR", "HIS"]:
        rec[f"b_{anc}"], rec[f"se_{anc}"], rec[f"af_{anc}"] = f(d.get(f"MVP_{anc}_beta")), f(d.get(f"MVP_{anc}_sebeta")), f(d.get(f"MVP_{anc}_af_alt"))
        rec[f"p_{anc}"] = 2 * norm.sf(abs(rec[f"b_{anc}"] / rec[f"se_{anc}"])) if rec[f"se_{anc}"] == rec[f"se_{anc}"] else np.nan
    rec["af_EUR_mvp"] = f(d.get("MVP_EUR_af_alt"))
    bs = np.array([rec[k] for k in ["b_fg13", "b_ukb", "b_mvp", "b_AFR", "b_HIS"]], float)
    ss = np.array([rec[k] for k in ["se_fg13", "se_ukb", "se_mvp", "se_AFR", "se_HIS"]], float)
    ok = ~np.isnan(bs) & ~np.isnan(ss)
    w = 1 / ss[ok] ** 2; b = (w * bs[ok]).sum() / w.sum(); se = math.sqrt(1 / w.sum()); q = (w * (bs[ok] - b) ** 2).sum(); k = ok.sum()
    rec.update(k_trans=int(k), or_trans=math.exp(b), lci_trans=math.exp(b - 1.96 * se), uci_trans=math.exp(b + 1.96 * se),
               p_trans=2 * norm.sf(abs(b / se)), i2_trans=max(0, (q - (k - 1)) / q) if q > 0 and k > 1 else 0)
    # non-European only (AFR + HIS)
    okn = ok.copy(); okn[:3] = False
    if okn.sum():
        w2 = 1 / ss[okn] ** 2; b2 = (w2 * bs[okn]).sum() / w2.sum(); s2 = math.sqrt(1 / w2.sum())
        rec.update(or_nonEUR=math.exp(b2), lci_nonEUR=math.exp(b2 - 1.96 * s2), uci_nonEUR=math.exp(b2 + 1.96 * s2), p_nonEUR=2 * norm.sf(abs(b2 / s2)))
    out.append(rec)
o = pd.DataFrame(out)
for anc in ["AFR", "HIS"]: o[f"or_{anc}"] = np.exp(o[f"b_{anc}"])
o.to_csv(f"{RES}/H_multiancestry.csv", index=False)
pd.set_option("display.width", 250)
print(o.groupby("gene")[["af_EUR_mvp", "af_AFR", "af_HIS"]].first().round(3))
show = o[(o.is_control) | (o.code.isin(["K11_CHOLELITH", "K11_ACUTPANC", "N14_ACUTERENFAIL", "K11_CHOLECYST", "K11_ILEUS"]))]
print(show[["gene", "code", "or_AFR", "p_AFR", "or_HIS", "p_HIS", "or_nonEUR", "lci_nonEUR", "uci_nonEUR", "p_nonEUR", "or_trans", "lci_trans", "uci_trans", "p_trans", "i2_trans"]].round(4).to_string(index=False))
