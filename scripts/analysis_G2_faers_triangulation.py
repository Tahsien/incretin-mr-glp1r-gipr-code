"""G2: FAERS reporting odds ratios (openFDA, all reports to date, any drug role) for the 20 outcomes, GLP-1RA class
(semaglutide, liraglutide, dulaglutide, exenatide, lixisenatide, tirzepatide, albiglutide; brand and generic names)
and tirzepatide alone, vs all other reports. ROR = (a/b)/(c/d); 95% CI on log scale; signal = lower CI > 1 and a >= 3.
Then triangulation against the genetic evidence (primary per-allele analysis + scaled cis instruments F2)."""
import json, math, numpy as np, pandas as pd
RES = "/home/claude/incretin_mr/results_confirmatory"
c = json.load(open(f"{RES}/faers_counts_raw.json")); N = c["N"]
def ror(a, nd, ne):
    b, cc = nd - a, ne - a; dd = N - nd - ne + a
    if min(a, b, cc, dd) <= 0: return (np.nan,) * 3
    r = (a / b) / (cc / dd); se = math.sqrt(1 / a + 1 / b + 1 / cc + 1 / dd)
    return r, math.exp(math.log(r) - 1.96 * se), math.exp(math.log(r) + 1.96 * se)
a = pd.read_csv(f"{RES}/A_replication.csv"); a = a[~a.is_control]
f2 = pd.read_csv(f"{RES}/F2_meta.csv")
rows = []
for code, out in a[["code", "outcome"]].drop_duplicates().values:
    ne = c.get(f"E_{code}")
    r = dict(code=code, outcome=out, faers_event_reports=ne)
    for lab, key, nd in [("class", "Ac", c["N_class_v2"]), ("tirzepatide", "At", c["N_tirz_v2"])]:
        aa = c.get(f"{key}_{code}"); rr = ror(aa, nd, ne) if aa is not None else (np.nan,) * 3
        r.update({f"a_{lab}": aa, f"ROR_{lab}": rr[0], f"lci_{lab}": rr[1], f"uci_{lab}": rr[2],
                  f"signal_{lab}": bool(aa and aa >= 3 and rr[1] > 1)})
    for g in ["GLP1R", "GIPR"]:
        x = a[(a.gene == g) & (a.code == code)].iloc[0]
        r[f"{g}_primary_OR"] = x.or_all; r[f"{g}_primary_lci"] = x.lci_all; r[f"{g}_primary_uci"] = x.uci_all; r[f"{g}_primary_p"] = x.p_all
        y = f2[(f2.gene == g) & (f2.outcome == code)]
        r[f"{g}_scaled_OR"] = y.OR.iloc[0] if len(y) else np.nan; r[f"{g}_scaled_q"] = y.q.iloc[0] if len(y) else np.nan
    rows.append(r)
t = pd.DataFrame(rows)
def cat(r):
    sig = r.signal_class
    harm_glp = (r.GLP1R_primary_lci > 1)
    if sig and harm_glp: return "FAERS signal supported by GLP1R genetics"
    if sig: return "FAERS signal not supported by genetics"
    if harm_glp: return "Genetic effect without FAERS signal"
    return "Neither"
t["triangulation"] = t.apply(cat, axis=1)
t.to_csv(f"{RES}/G2_faers_triangulation.csv", index=False)
pd.set_option("display.width", 250)
print(t[["outcome", "a_class", "ROR_class", "lci_class", "ROR_tirzepatide", "GLP1R_primary_OR", "GLP1R_primary_lci", "GLP1R_primary_uci", "GIPR_primary_OR", "triangulation"]].round(2).to_string(index=False))
print(t.triangulation.value_counts().to_string())
