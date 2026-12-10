"""GTEx v8 lookup (full summary statistics are not openly available, so formal coloc.abf in GTEx tissues was not possible).
For GLP1R (eGene in pancreas and stomach): LD (FinnGen R12) between the eQTL lead and the T2D leads / instruments,
and direction agreement between eQTL slope and MVP T2D beta for variants significant in GTEx."""
import os, gzip, numpy as np, pandas as pd, pysam
os.environ.setdefault("CURL_CA_BUNDLE", "/root/.ccr/ca-bundle.crt")
G = "/root/mrdata/gtex/GTEx_Analysis_v8_eQTL"; RES = "/home/claude/incretin_mr/results_confirmatory"
LD = pysam.TabixFile("https://storage.googleapis.com/finngen-public-data-r12/ld_matrix/finngen_r12_chr6_ld.tsv.gz")
t2d = pd.read_csv("/root/mrdata/meta/regions/T2D.tsv.gz", sep="\t", dtype={"#CHR": str}).rename(columns={"#CHR": "CHR"})
t2d = t2d[(t2d.CHR == "6") & t2d.POS.between(38948781, 39191303)].drop_duplicates(["POS", "REF", "ALT"])
t2d["p"] = pd.to_numeric(t2d.MVP_EUR_pval, errors="coerce"); t2d["b"] = pd.to_numeric(t2d.MVP_EUR_beta, errors="coerce")
lead = t2d.sort_values("p").iloc[0]
print("MVP T2D lead in GLP1R window:", lead.rsid, lead.POS, f"p={lead.p:.1e}")
def r_with(pos, ref, alt, targets):
    me = f"chr6_{pos}_{ref}_{alt}"; out = {}
    for line in LD.fetch("6", pos - 1, pos):
        x = line.split("\t")
        if x[2] == me and x[3] in targets: out[x[3]] = float(x[4])
    return out
rows = []
for t in ["Pancreas", "Stomach"]:
    sp = pd.read_csv(f"{G}/{t}.v8.signif_variant_gene_pairs.txt.gz", sep="\t")
    sp = sp[sp.gene_id.str.startswith("ENSG00000112164")].copy()
    v = sp.variant_id.str.split("_", expand=True); sp["POS"] = v[1].astype(int); sp["REF"] = v[2]; sp["ALT"] = v[3]
    top = sp.sort_values("pval_nominal").iloc[0]
    m = sp.merge(t2d[["POS", "REF", "ALT", "b", "p", "rsid"]], on=["POS", "REF", "ALT"])  # same allele coding (GRCh38 ref/alt)
    agree = (np.sign(m.slope) == -np.sign(m.b))  # higher expression with T2D-lowering allele
    targ = {f"chr6_{lead.POS}_{lead.REF}_{lead.ALT}": "T2D lead", "chr6_39079018_G_A": "rs10305492 (Ala316Thr)"}
    r = r_with(int(top.POS), top.REF, top.ALT, targ)
    rows.append(dict(tissue=t, eqtl_lead=top.variant_id, eqtl_lead_p=top.pval_nominal, eqtl_lead_slope=top.slope,
                     n_signif=len(sp), n_matched_T2D=len(m), n_T2D_p_lt_1e5=int((m.p < 1e-5).sum()),
                     pct_higher_expr_with_T2D_lowering=round(100 * agree.mean(), 1) if len(m) else np.nan,
                     pct_among_T2D_p_lt_1e5=round(100 * agree[m.p < 1e-5].mean(), 1) if (m.p < 1e-5).any() else np.nan,
                     r_eqtl_lead_vs_T2D_lead=r.get(list(targ)[0], 0.0), r_eqtl_lead_vs_rs10305492=r.get("chr6_39079018_G_A", 0.0),
                     T2D_p_at_eqtl_lead=float(t2d[(t2d.POS == top.POS)].p.min()) if (t2d.POS == top.POS).any() else np.nan))
res = pd.DataFrame(rows); res.to_csv(f"{RES}/GTEx_lookup.csv", index=False)
pd.set_option("display.width", 250); print(res.T.to_string())
