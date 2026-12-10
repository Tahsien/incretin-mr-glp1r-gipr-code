"""Confirmatory analyses A (replication), B (scaled Wald ratios) and E (GLP1R vs GIPR contrast).
Discovery = FinnGen R13 (results/functional_variants.csv, already run).
Replication = UK Biobank and MVP European, per-cohort columns of the FinnGen R12 meta-analysis files.
Both variants are oriented to the drug-like allele, which is the ALT allele in these files
(GLP1R rs10305492 6:39079018 G>A; GIPR rs1800437 19:45678134 G>C)."""
import gzip, csv, math, os
import numpy as np, pandas as pd
from scipy.stats import norm

R = "/root/mrdata/meta/regions"; RES = "/home/claude/incretin_mr/results_confirmatory"
os.makedirs(RES, exist_ok=True)
VAR = {"GLP1R": ("6", 39079018, "G", "A", "rs10305492"), "GIPR": ("19", 45678134, "G", "C", "rs1800437")}
CONTROLS = {"T2D", "E4_OBESITY", "G6_SLEEPAPNO"}
disc = pd.read_csv("/home/claude/incretin_mr/incretin_mr/results/functional_variants.csv")
labels = dict(zip(disc.code, disc.outcome)); domain = dict(zip(disc.code, disc.domain))

def num(x):
    try: return float(x)
    except: return np.nan

def get_row(code, gene):
    c, p, ref, alt, _ = VAR[gene]
    with gzip.open(f"{R}/{code}.tsv.gz", "rt") as f:
        hdr = f.readline().lstrip("#").rstrip("\n").split("\t")
        for line in f:
            x = line.rstrip("\n").split("\t")
            if x[0] == c and int(x[1]) == p and x[2] == ref and x[3] == alt:
                return dict(zip(hdr, x))
    return None

def cohort(d, prefix):
    # column prefixes differ between the two file families
    for pre in prefix:
        if f"{pre}_beta" in d:
            return num(d[f"{pre}_beta"]), num(d[f"{pre}_sebeta"]), num(d.get(f"{pre}_af_alt", "nan"))
    return np.nan, np.nan, np.nan

def fe(bs, ses):
    bs, ses = np.array(bs, float), np.array(ses, float); ok = ~np.isnan(bs) & ~np.isnan(ses)
    if ok.sum() == 0: return np.nan, np.nan, np.nan, np.nan, 0
    w = 1 / ses[ok] ** 2; b = (w * bs[ok]).sum() / w.sum(); se = math.sqrt(1 / w.sum())
    q = (w * (bs[ok] - b) ** 2).sum(); k = ok.sum()
    i2 = max(0, (q - (k - 1)) / q) if k > 1 and q > 0 else 0.0
    return b, se, 2 * norm.sf(abs(b / se)), i2, k

ends = [l.strip() for l in open("/root/mrdata/meta/endpoints.txt") if l.strip()]
rows = []
for gene in VAR:
    for code in ends:
        dr = disc[(disc.gene == gene) & (disc.code == code)].iloc[0]
        b_fg, se_fg = math.log(dr["or"]), (math.log(dr["uci"]) - math.log(dr["lci"])) / (2 * 1.96)
        rec = dict(gene=gene, code=code, outcome=labels[code], domain=domain[code], is_control=code in CONTROLS,
                   b_fg13=b_fg, se_fg13=se_fg, p_fg13=dr["p"], q_fg13=dr["fdr"],
                   b_ukb=np.nan, se_ukb=np.nan, b_mvp=np.nan, se_mvp=np.nan)
        if os.path.exists(f"{R}/{code}.tsv.gz"):
            d = get_row(code, gene)
            if d:
                rec["b_ukb"], rec["se_ukb"], rec["af_ukb"] = cohort(d, ["ukbb", "UKBB"])
                rec["b_mvp"], rec["se_mvp"], rec["af_mvp"] = cohort(d, ["MVP_EUR"])
        rows.append(rec)
r = pd.DataFrame(rows)
for c in ["ukb", "mvp"]:
    r[f"p_{c}"] = 2 * norm.sf((r[f"b_{c}"] / r[f"se_{c}"]).abs())
# replication meta (UKB + MVP, independent of discovery) and overall meta (FG R13 + UKB + MVP)
rep = r.apply(lambda x: fe([x.b_ukb, x.b_mvp], [x.se_ukb, x.se_mvp]), axis=1, result_type="expand")
r[["b_rep", "se_rep", "p_rep", "i2_rep", "k_rep"]] = rep
allm = r.apply(lambda x: fe([x.b_fg13, x.b_ukb, x.b_mvp], [x.se_fg13, x.se_ukb, x.se_mvp]), axis=1, result_type="expand")
r[["b_all", "se_all", "p_all", "i2_all", "k_all"]] = allm
# BH across non-control UKB tests (pre-registered replication cohort), for information only
m = ~r.is_control & r.p_ukb.notna()
r.loc[m, "q_ukb"] = pd.Series(r.loc[m, "p_ukb"]).pipe(lambda p: p * len(p) / p.rank(method="max")).values
r.loc[m, "q_ukb"] = np.minimum.accumulate(r.loc[m].sort_values("p_ukb", ascending=False)["q_ukb"]).reindex(r.loc[m].index).clip(upper=1)
# replication verdict (section 6): same direction and p < 0.05 in UKB alone
r["replicates_ukb"] = (np.sign(r.b_ukb) == np.sign(r.b_fg13)) & (r.p_ukb < 0.05)
for c in ["fg13", "ukb", "mvp", "rep", "all"]:
    r[f"or_{c}"] = np.exp(r[f"b_{c}"]); r[f"lci_{c}"] = np.exp(r[f"b_{c}"] - 1.96 * r[f"se_{c}"]); r[f"uci_{c}"] = np.exp(r[f"b_{c}"] + 1.96 * r[f"se_{c}"])
r.to_csv(f"{RES}/A_replication.csv", index=False)

# ---------------- B: scaled Wald ratios ----------------
# Exposure effects are taken from a cohort independent of each outcome cohort.
#  GLP1R: per unit lower log-odds of T2D. Exposure from MVP EUR T2D for FG and UKB outcomes; from UKB T2D for MVP outcomes.
#  GIPR : per SD lower BMI. Exposure from UKB BMI for FG and MVP outcomes; from FinnGen R12 BMI for UKB outcomes.
t2d = {g: get_row("T2D", g) for g in VAR}; bmi = {g: get_row("BMI", g) for g in VAR}
def bmi_sd(b, se, af, n):  # kg/m2 -> SD units, SD estimated from the SE (se ~ sd/sqrt(2pqN))
    sd = se * math.sqrt(2 * af * (1 - af) * n); return b / sd, se / sd, sd
expo = {}
bu, su, au = cohort(bmi["GIPR"], ["UKBB"]); bf, sf, af_ = cohort(bmi["GIPR"], ["FINNGEN"])
nu = float(bmi["GIPR"].get("UKBB_N", 419316) or 419316) if "UKBB_N" in bmi["GIPR"] else 419316
print("BMI GIPR UKB per allele kg/m2:", bu, su, "FG:", bf, sf)
# SDs: use published-scale approximation from the data
ub, us, usd = bmi_sd(bu, su, au, 419316); fb, fs, fsd = bmi_sd(bf, sf, af_, 362327)
print(f"Implied BMI SD: UKB {usd:.2f}, FinnGen {fsd:.2f} kg/m2")
bm, sm, _ = cohort(t2d["GLP1R"], ["MVP_EUR"]); bk, sk, _ = cohort(t2d["GLP1R"], ["ukbb"])
expo["GLP1R"] = {"fg13": (bm, sm, "MVP EUR T2D"), "ukb": (bm, sm, "MVP EUR T2D"), "mvp": (bk, sk, "UKB T2D")}
expo["GIPR"] = {"fg13": (ub, us, "UKB BMI"), "ukb": (fb, fs, "FinnGen R12 BMI"), "mvp": (ub, us, "UKB BMI")}
print("Exposure (per drug-like allele):", {g: {k: (round(v[0], 4), round(v[1], 4), v[2]) for k, v in d.items()} for g, d in expo.items()})
wr = []
for _, x in r.iterrows():
    out = dict(gene=x.gene, code=x.code, outcome=x.outcome, is_control=x.is_control)
    bs, ss = [], []
    for c in ["fg13", "ukb", "mvp"]:
        bx, sx, _ = expo[x.gene][c]; by, sy = x[f"b_{c}"], x[f"se_{c}"]
        if np.isnan(by): continue
        # exposure "lower" is the drug direction: divide by -bx so the ratio is per unit LOWER exposure
        w = by / (-bx); sw = math.sqrt(sy ** 2 / bx ** 2 + by ** 2 * sx ** 2 / bx ** 4)
        out[f"wald_{c}"], out[f"wald_se_{c}"] = w, sw; bs.append(w); ss.append(sw)
    b, se, p, i2, k = fe(bs, ss)
    out.update(wald_meta=b, wald_se_meta=se, p_meta=p, k=k, or_meta=math.exp(b), lci=math.exp(b - 1.96 * se), uci=math.exp(b + 1.96 * se))
    wr.append(out)
wr = pd.DataFrame(wr); wr.to_csv(f"{RES}/B_scaled_wald.csv", index=False)

# ---------------- E: GLP1R vs GIPR contrast ----------------
e = r.pivot(index="code", columns="gene", values=["b_all", "se_all"])
con = pd.DataFrame({"code": e.index,
    "diff_logOR_GLP1R_minus_GIPR": e[("b_all", "GLP1R")] - e[("b_all", "GIPR")],
    "se": np.sqrt(e[("se_all", "GLP1R")] ** 2 + e[("se_all", "GIPR")] ** 2)})
con["p"] = 2 * norm.sf((con.iloc[:, 1] / con.se).abs()); con["outcome"] = con.code.map(labels)
con["is_control"] = con.code.isin(CONTROLS)
m = ~con.is_control
p = con.loc[m, "p"]; o = p.sort_values(ascending=False); q = (o * len(o) / o.rank(method="max")).cummin().clip(upper=1)
con.loc[m, "q"] = q.reindex(p.index)
con.to_csv(f"{RES}/E_contrast.csv", index=False)

pd.set_option("display.width", 250); pd.set_option("display.max_rows", 100)
show = r[["gene", "code", "or_fg13", "q_fg13", "or_ukb", "lci_ukb", "uci_ukb", "p_ukb", "or_mvp", "p_mvp", "or_all", "lci_all", "uci_all", "p_all", "i2_all", "replicates_ukb"]]
print(show.round(4).to_string(index=False))
print(wr[["gene", "code", "or_meta", "lci", "uci", "p_meta", "k"]].round(4).to_string(index=False))
print(con.sort_values("p").round(4).head(8).to_string(index=False))
