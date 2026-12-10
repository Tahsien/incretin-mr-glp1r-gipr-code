"""Analysis F2 (upgrade of F): scaled cis instruments with every outcome cohort paired to a non-overlapping exposure cohort.
GLP1R (per unit T2D log-odds): exposure MVP EUR T2D -> outcomes FinnGen R12, UK Biobank.
GIPR  (per SD BMI): exposure UKB BMI -> outcomes FinnGen R12, MVP EUR; exposure FinnGen R12 BMI -> outcome UK Biobank.
Instruments: cis +/-100 kb, p < 5e-8 in the exposure cohort, biallelic SNVs, clumped r2 < 0.1 using complete LD from 673 non-Finnish
European genomes (gnomAD v3.1.2 HGDP+1KG), F > 10. Variants absent from the reference panel are dropped.
(v1 used FinnGen R12 LD, which lacks many variants; superseded, kept as analysis_F2_build_v1_finngenLD.py.)
Oriented to the exposure-lowering (drug-like) allele."""
import os, numpy as np, pandas as pd, pysam
os.environ.setdefault("CURL_CA_BUNDLE", "/root/.ccr/ca-bundle.crt")
R = "/root/mrdata/meta/regions"; RES = "/home/claude/incretin_mr/results_confirmatory"
import json
_m = pd.read_csv("/root/mrdata/ldref/meta.tsv.gz", sep="\t", low_memory=False)
_meta = _m.hgdp_tgp_meta.apply(lambda x: json.loads(x) if isinstance(x, str) else {})
EUR = _m[(_meta.apply(lambda q: q.get("genetic_region")) == "EUR") & (_meta.apply(lambda q: q.get("population")) != "FIN") & (_m.high_quality == True)].s.tolist()
VU = "https://storage.googleapis.com/gcp-public-data--gnomad/release/3.1.2/vcf/genomes/gnomad.genomes.v3.1.2.hgdp_tgp.chr{}.vcf.bgz"
VCF = {}
for _c in ("6", "19"):
    VCF[_c] = pysam.VariantFile(VU.format(_c)); VCF[_c].subset_samples(EUR)
def reg(code):
    d = pd.read_csv(f"{R}/{code}.tsv.gz", sep="\t", dtype={"#CHR": str}).rename(columns={"#CHR": "CHR"})
    return d.drop_duplicates(["CHR", "POS", "REF", "ALT"])
def num(s): return pd.to_numeric(s, errors="coerce")
GENE = {"GLP1R": ("6", 38948781, 39191303), "GIPR": ("19", 45568221, 45783722)}
PAIRS = [("GLP1R", "T2D", "MVP_EUR", 1.0, ["fg", "ukbb"]),
         ("GIPR", "BMI", "UKBB", 4.62, ["fg", "MVP_EUR"]),
         ("GIPR", "BMI", "FINNGEN", 5.21, ["ukbb"])]
LAB = {"fg": "FinnGen R12", "ukbb": "UKB", "MVP_EUR": "MVP EUR"}
ALT_PRE = {"fg": ["fg", "FINNGEN"], "ukbb": ["ukbb", "UKBB"], "MVP_EUR": ["MVP_EUR"]}
ends = list(dict.fromkeys([l.strip() for l in open("/root/mrdata/meta/endpoints.txt") if l.strip()]))
rows, insts = [], []
for gene, ecode, epre, sd, outs in PAIRS:
    c, lo, hi = GENE[gene]
    d = reg(ecode); d = d[(d.CHR == c) & d.POS.between(lo, hi) & (d.REF.str.len() == 1) & (d.ALT.str.len() == 1)].copy()
    d["b"], d["s"], d["p"] = num(d[f"{epre}_beta"]) / sd, num(d[f"{epre}_sebeta"]) / sd, num(d[f"{epre}_pval"])
    d = d[d.p < 5e-8].sort_values("p").reset_index(drop=True)
    G, ok = [], []
    for i, r in d.iterrows():
        hit = None
        for rec in VCF[c].fetch(f"chr{c}", int(r.POS) - 1, int(r.POS)):
            if rec.pos == r.POS and len(rec.alts) == 1 and {rec.ref, rec.alts[0]} == {r.REF, r.ALT}: hit = rec; break
        if hit is None: continue
        dos = np.array([sum(a for a in x["GT"] if a is not None) if None not in x["GT"] else np.nan for x in hit.samples.values()], float)
        if np.nanstd(dos) == 0: continue
        G.append(np.where(np.isnan(dos), np.nanmean(dos), dos)); ok.append(i)
    Rm = np.corrcoef(np.array(G)) ** 2; pos_ = {i: k for k, i in enumerate(ok)}
    keep = []
    for i in ok:
        if all(Rm[pos_[i], pos_[k]] < 0.1 for k in keep): keep.append(i)
    print(gene, epre, "candidates", len(d), "in panel", len(ok), flush=True)
    ins = d.loc[keep].copy(); ins["sign"] = np.sign(-ins.b); ins["bx"] = ins.b * ins.sign; ins["sx"] = ins.s
    ins["exposure"] = f"{ecode} ({epre})"; ins["gene"] = gene; ins["F"] = (ins.b / ins.s) ** 2
    insts.append(ins[["gene", "exposure", "SNP", "rsid", "POS", "bx", "sx", "p", "F"]])
    print(gene, epre, "instruments:", len(ins), flush=True)
    for code in dict.fromkeys(ends + ["T2D", "E4_OBESITY", "G6_SLEEPAPNO"]):
        if not os.path.exists(f"{R}/{code}.tsv.gz"): continue
        o = reg(code).drop(columns=["SNP"], errors="ignore")
        m = ins[["CHR", "POS", "REF", "ALT", "SNP", "bx", "sx", "sign"]].merge(o, on=["CHR", "POS", "REF", "ALT"])
        for oc in outs:
            pre = next((p for p in ALT_PRE[oc] if f"{p}_beta" in m.columns), None)
            if pre is None: continue
            by, sy = num(m[f"{pre}_beta"]) * m.sign, num(m[f"{pre}_sebeta"])
            for k in range(len(m)):
                if np.isnan(by.iloc[k]) or np.isnan(sy.iloc[k]): continue
                rows.append(dict(gene=gene, exposure=f"{ecode} ({epre})", outcome=code, cohort=LAB[oc], snp=m.SNP.iloc[k],
                                 bx=m.bx.iloc[k], sx=m.sx.iloc[k], by=by.iloc[k], sy=sy.iloc[k]))
pd.concat(insts).to_csv(f"{RES}/F2_instruments.csv", index=False)
pd.DataFrame(rows).to_csv(f"{RES}/F2_harmonised.csv", index=False); print("rows", len(rows))
