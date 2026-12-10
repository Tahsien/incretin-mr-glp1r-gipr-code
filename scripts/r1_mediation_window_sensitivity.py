"""Confirmatory analysis C: does lower BMI explain the GIPR Glu354Gln -> lower gallstone association?
Two-step MR with cross-cohort pairing so exposure and outcome samples never overlap:
  pair UKB->FG : BMI instruments and effects from UK Biobank, gallstone outcome from FinnGen R12
  pair UKB->MVP: BMI from UK Biobank, gallstones from MVP European
  pair FG->UKB : BMI from FinnGen R12, gallstones from UK Biobank
Instruments: p < 5e-8 in the exposure cohort, distance-clumped (1 Mb, keep lowest p), GIPR region +/-1 Mb removed.
No individual-level LD panel is available in this session, so clumping is by distance only (stated as a limitation)."""
import os, math, json
import numpy as np, pandas as pd, pysam
from scipy.stats import norm
os.environ.setdefault("CURL_CA_BUNDLE", "/root/.ccr/ca-bundle.crt")
RES = "revision1/results/R10_mediation_w5000000"; import os; os.makedirs(RES, exist_ok=True); rng = np.random.default_rng(20261107)
bmi = pd.read_csv("/root/mrdata/bmi/bmi_gws.tsv", sep="\t").rename(columns={"#CHR": "CHR"})
bmi["CHR"] = bmi.CHR.astype(str)
N = {"FINNGEN": 362327, "UKBB": 419316}

def clump(df, p, window=5000000):
    df = df[df[p] < 5e-8].sort_values(p); kept = []
    occ = {}
    for _, r in df.iterrows():
        lst = occ.setdefault(r.CHR, [])
        if all(abs(r.POS - q) > window for q in lst): lst.append(r.POS); kept.append(r)
    return pd.DataFrame(kept)

def sd_y(df, pre):  # trait SD in kg/m2 implied by SE ~ SD / sqrt(2pqN)
    af = df[f"{pre}_af_alt"]; return float(np.median(df[f"{pre}_sebeta"] * np.sqrt(2 * af * (1 - af) * N[pre])))

notgipr = ~((bmi.CHR == "19") & (bmi.POS.between(44_678_000, 46_678_000)))
mhc = (bmi.CHR == "6") & bmi.POS.between(25_000_000, 34_000_000)
bmi = bmi[notgipr & ~mhc & (bmi.REF.str.len() == 1) & (bmi.ALT.str.len() == 1)]
sel = {"UKBB": clump(bmi.dropna(subset=["UKBB_pval"]), "UKBB_pval"), "FINNGEN": clump(bmi.dropna(subset=["FINNGEN_pval"]), "FINNGEN_pval")}
SD = {pre: sd_y(bmi.dropna(subset=[f"{pre}_beta"]), pre) for pre in N}
print({k: len(v) for k, v in sel.items()}, "SD kg/m2:", {k: round(v, 2) for k, v in SD.items()})

# fetch gallstone effects for every selected SNP (remote tabix, FinnGen R12 + MVP + UKBB file)
url = "https://storage.googleapis.com/finngen-public-data-r12/meta_analysis/mvp_ukbb/summary_stats/K11_CHOLELITH_meta_out.tsv.gz"
tf = pysam.TabixFile(url); hdr = tf.header[-1].lstrip("#").split("\t")
need = pd.concat(sel.values())[["CHR", "POS", "REF", "ALT"]].drop_duplicates()
out = {}
for _, s in need.iterrows():
    for line in tf.fetch(s.CHR, s.POS - 1, s.POS):
        x = dict(zip(hdr, line.split("\t")))
        if int(x["POS"]) == s.POS and x["REF"] == s.REF and x["ALT"] == s.ALT: out[(s.CHR, s.POS)] = x
print("outcome rows found:", len(out), "of", len(need))
def f(x):
    try: return float(x)
    except: return np.nan

def mr(bx, sx, by, sy):
    w = sx * 0 + 1 / sy ** 2; ratio = by / bx
    # IVW (multiplicative random effects)
    b = np.sum(w * bx * by) / np.sum(w * bx ** 2); res = by - b * bx
    phi = max(1, np.sum(w * res ** 2) / (len(bx) - 1)); se = math.sqrt(phi / np.sum(w * bx ** 2))
    # weighted median (Bowden 2016), second-order weights
    sr = np.sqrt(sy ** 2 / bx ** 2 + by ** 2 * sx ** 2 / bx ** 4); ww = 1 / sr ** 2
    o = np.argsort(ratio); cw = (np.cumsum(ww[o]) - 0.5 * ww[o]) / ww.sum()
    wm = np.interp(0.5, cw, ratio[o])
    boots = []
    for _ in range(1000):
        rb = rng.normal(by, sy) / rng.normal(bx, sx); ob = np.argsort(rb); cb = (np.cumsum(ww[ob]) - 0.5 * ww[ob]) / ww.sum()
        boots.append(np.interp(0.5, cb, rb[ob]))
    wmse = float(np.std(boots))
    # MR-Egger (orient to positive bx)
    sgn = np.sign(bx); X = np.c_[np.ones_like(bx), np.abs(bx)]; Y = by * sgn; W = np.diag(w)
    beta = np.linalg.solve(X.T @ W @ X, X.T @ W @ Y); r2 = Y - X @ beta
    ph = max(1, (w * r2 ** 2).sum() / (len(bx) - 2)); cov = np.linalg.inv(X.T @ W @ X) * ph
    return dict(nsnp=len(bx), ivw=b, ivw_se=se, ivw_p=2 * norm.sf(abs(b / se)), wm=wm, wm_se=wmse,
                wm_p=2 * norm.sf(abs(wm / wmse)), egger=beta[1], egger_se=math.sqrt(cov[1, 1]),
                egger_int=beta[0], egger_int_p=2 * norm.sf(abs(beta[0] / math.sqrt(cov[0, 0]))), phi=phi)

# GIPR per-allele effects (drug-like C allele), from the region files
import gzip
def gipr(code):
    with gzip.open(f"/root/mrdata/meta/regions/{code}.tsv.gz", "rt") as fh:
        h = fh.readline().lstrip("#").rstrip("\n").split("\t")
        for l in fh:
            x = dict(zip(h, l.rstrip("\n").split("\t")))
            if x["CHR"] == "19" and x["POS"] == "45678134" and x["ALT"] == "C": return x
gb, gc = gipr("BMI"), gipr("K11_CHOLELITH")

pairs = [("UKBB", "fg", "UKB BMI -> FinnGen R12 gallstones"), ("UKBB", "MVP_EUR", "UKB BMI -> MVP EUR gallstones"),
         ("FINNGEN", "ukbb", "FinnGen R12 BMI -> UKB gallstones")]
results = []
for expo, outc, lab in pairs:
    s = sel[expo]; rows = []
    for _, r in s.iterrows():
        o = out.get((r.CHR, r.POS))
        if o is None: continue
        by, sy = f(o[f"{outc}_beta"]), f(o[f"{outc}_sebeta"])
        if np.isnan(by) or np.isnan(sy): continue
        rows.append((r[f"{expo}_beta"] / SD[expo], r[f"{expo}_sebeta"] / SD[expo], by, sy))
    a = np.array(rows); m = mr(a[:, 0], a[:, 1], a[:, 2], a[:, 3])
    pd.DataFrame(a, columns=["bx_sd", "sx_sd", "by", "sy"]).to_csv(f"{RES}/C_instruments_{expo}_to_{outc}.csv", index=False)
    # GIPR: per-allele BMI effect (SD) in the exposure cohort, per-allele gallstone effect in the outcome cohort
    gbx, gsx = f(gb[f"{expo}_beta"]) / SD[expo], f(gb[f"{expo}_sebeta"]) / SD[expo]
    gby, gsy = f(gc[f"{outc}_beta"]), f(gc[f"{outc}_sebeta"])
    # expected via BMI = gbx * beta_BMI ; direct = observed - expected ; proportion = expected / observed
    sims = []
    for _ in range(20000):
        bx_ = rng.normal(gbx, gsx); bm_ = rng.normal(m["ivw"], m["ivw_se"]); by_ = rng.normal(gby, gsy)
        sims.append((bx_ * bm_, by_ - bx_ * bm_, bx_ * bm_ / by_))
    sims = np.array(sims); exp_, dir_ = gbx * m["ivw"], gby - gbx * m["ivw"]
    rec = dict(pair=lab, **m, or_bmi_per_sd=math.exp(m["ivw"]), or_bmi_lci=math.exp(m["ivw"] - 1.96 * m["ivw_se"]),
               or_bmi_uci=math.exp(m["ivw"] + 1.96 * m["ivw_se"]),
               gipr_bmi_sd=gbx, gipr_bmi_sd_se=gsx, gipr_gall_logor=gby, gipr_gall_se=gsy,
               gipr_wald_per_sd_lower=gby / -gbx, expected_logor_via_bmi=exp_, direct_logor=dir_,
               direct_se=float(np.std(sims[:, 1])), prop_mediated=exp_ / gby,
               prop_lci=float(np.percentile(sims[:, 2], 2.5)), prop_uci=float(np.percentile(sims[:, 2], 97.5)))
    rec["direct_or"] = math.exp(dir_); rec["direct_lci"] = math.exp(dir_ - 1.96 * rec["direct_se"])
    rec["direct_uci"] = math.exp(dir_ + 1.96 * rec["direct_se"]); rec["direct_p"] = 2 * norm.sf(abs(dir_ / rec["direct_se"]))
    results.append(rec)
res = pd.DataFrame(results)
# pooled direct (BMI-adjusted) effect across the three non-overlapping pairs
w = 1 / res.direct_se ** 2; pdir = (w * res.direct_logor).sum() / w.sum(); pse = math.sqrt(1 / w.sum())
we = 1 / res.ivw_se ** 2
pooled = dict(pair="Pooled (fixed effect)", direct_logor=pdir, direct_se=pse, direct_or=math.exp(pdir),
              direct_lci=math.exp(pdir - 1.96 * pse), direct_uci=math.exp(pdir + 1.96 * pse), direct_p=2 * norm.sf(abs(pdir / pse)),
              ivw=(we * res.ivw).sum() / we.sum())
res = pd.concat([res, pd.DataFrame([pooled])], ignore_index=True)
res.to_csv(f"{RES}/C_bmi_mediation.csv", index=False)
pd.set_option("display.width", 250)
print(res[["pair", "nsnp", "or_bmi_per_sd", "or_bmi_lci", "or_bmi_uci", "phi", "wm", "egger", "egger_int_p", "gipr_bmi_sd",
           "gipr_wald_per_sd_lower", "prop_mediated", "prop_lci", "prop_uci", "direct_or", "direct_lci", "direct_uci", "direct_p"]].round(4).T.to_string())
json.dump({"SD_kg_m2": SD, "n_instruments": {k: len(v) for k, v in sel.items()}}, open(f"{RES}/C_meta.json", "w"))
