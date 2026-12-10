"""Analysis F (exploratory): secondary cis instruments.
GLP1R: cis +/-100 kb (GRCh38 38.95-39.19 Mb), T2D p < 5e-8 in MVP EUR (oriented to T2D-lowering allele).
GIPR : cis +/-100 kb (45.57-45.78 Mb), BMI p < 5e-8 in UK Biobank (oriented to BMI-lowering allele, SD units).
Clumping r2 < 0.1 with FinnGen R12 in-sample LD (greedy by p). F > 10 by construction.
Outcomes: FinnGen R12 and UK Biobank (GLP1R; exposure from MVP, no overlap) / FinnGen R12 only (GIPR; exposure from UKB).
Writes a long harmonised table for R (MendelianRandomization)."""
import os, numpy as np, pandas as pd, pysam
from scipy.stats import norm
os.environ.setdefault("CURL_CA_BUNDLE", "/root/.ccr/ca-bundle.crt")
R = "/root/mrdata/meta/regions"; RES = "/home/claude/incretin_mr/results_confirmatory"
B = "https://storage.googleapis.com/finngen-public-data-r12/ld_matrix/finngen_r12_chr{}_ld.tsv.gz"
def reg(code):
    d = pd.read_csv(f"{R}/{code}.tsv.gz", sep="\t", dtype={"#CHR": str}).rename(columns={"#CHR": "CHR"})
    return d.drop_duplicates(["CHR", "POS", "REF", "ALT"])
def col(d, c): return pd.to_numeric(d[c], errors="coerce")
cfg = {"GLP1R": dict(chr="6", lo=38948781, hi=39191303, code="T2D", pre="MVP_EUR", sd=1.0, outc=["fg", "ukbb"]),
       "GIPR":  dict(chr="19", lo=45568221, hi=45783722, code="BMI", pre="UKBB", sd=4.62, outc=["FINNGEN_OR_fg"])}
ends = [l.strip() for l in open("/root/mrdata/meta/endpoints.txt") if l.strip()]
rows, inst_out = [], []
for g, c in cfg.items():
    d = reg(c["code"]); d = d[(d.CHR == c["chr"]) & d.POS.between(c["lo"], c["hi"])]
    d["b"], d["s"], d["p"] = col(d, f"{c['pre']}_beta") / c["sd"], col(d, f"{c['pre']}_sebeta") / c["sd"], col(d, f"{c['pre']}_pval")
    d = d[(d.p < 5e-8) & (d.REF.str.len() == 1) & (d.ALT.str.len() == 1)].sort_values("p").reset_index(drop=True)
    tf = pysam.TabixFile(B.format(c["chr"])); keep = []
    ids = {f"chr{c['chr']}_{r.POS}_{r.REF}_{r.ALT}": i for i, r in d.iterrows()}
    r2 = {}
    for i, r in d.iterrows():
        me = f"chr{c['chr']}_{r.POS}_{r.REF}_{r.ALT}"
        for line in tf.fetch(c["chr"], r.POS - 1, r.POS):
            x = line.split("\t")
            if x[2] == me and x[3] in ids: r2[(i, ids[x[3]])] = float(x[5])
    for i in range(len(d)):
        if all(r2.get((i, k), r2.get((k, i), 0.0)) < 0.1 for k in keep): keep.append(i)
    ins = d.loc[keep].copy()
    sign = np.sign(-ins.b)  # orient to the drug-like (exposure-lowering) allele
    ins["bx"] = ins.b * sign; ins["sx"] = ins.s; ins["sign"] = sign; ins["F"] = (ins.b / ins.s) ** 2
    ins["gene"] = g; inst_out.append(ins[["gene", "SNP", "rsid", "POS", "bx", "sx", "p", "F"]])
    print(g, "instruments after clumping:", len(ins), list(ins.rsid), flush=True)
    for code in dict.fromkeys(ends + ["T2D", "E4_OBESITY", "G6_SLEEPAPNO"]):
        if not os.path.exists(f"{R}/{code}.tsv.gz"): continue
        o = reg(code)
        m = ins[["CHR", "POS", "REF", "ALT", "SNP", "bx", "sx", "sign"]].merge(o.drop(columns=["SNP"], errors="ignore"), on=["CHR", "POS", "REF", "ALT"])
        for oc in (["fg", "ukbb"] if g == "GLP1R" else ["fg"]):
            cands = [oc, {"fg": "FINNGEN", "ukbb": "UKBB"}[oc]]
            pre = next((p for p in cands if f"{p}_beta" in m.columns), None)
            if pre is None: continue
            by, sy = col(m, f"{pre}_beta") * m.sign, col(m, f"{pre}_sebeta")
            for k in range(len(m)):
                if np.isnan(by.iloc[k]) or np.isnan(sy.iloc[k]): continue
                rows.append(dict(gene=g, outcome=code, cohort={"fg": "FinnGen R12", "ukbb": "UKB"}[oc], snp=m.SNP.iloc[k],
                                 bx=m.bx.iloc[k], sx=m.sx.iloc[k], by=by.iloc[k], sy=sy.iloc[k]))
pd.concat(inst_out).to_csv(f"{RES}/F_instruments.csv", index=False)
pd.DataFrame(rows).to_csv(f"{RES}/F_harmonised.csv", index=False)
print("harmonised rows:", len(rows))
