"""Complete (untruncated) LD for the GIPR region from gnomAD v3.1.2 HGDP+1KG genotypes, non-Finnish Europeans
(genetic_region EUR, population != FIN, high-quality samples). Variants: UK Biobank BMI and cholelithiasis summary
statistics (FinnGen R12 meta files, per-cohort UKBB columns), 45.43-45.93 Mb GRCh38, biallelic SNVs, MAF >= 1% in UKB,
p < 0.01 for either trait, plus rs1800437. Alleles matched to the VCF REF/ALT; dosage = ALT count."""
import os, json, numpy as np, pandas as pd, pysam
from scipy.stats import norm
os.environ.setdefault("CURL_CA_BUNDLE", "/root/.ccr/ca-bundle.crt")
OUT = "/root/mrdata/ldref"; VCF = "https://storage.googleapis.com/gcp-public-data--gnomad/release/3.1.2/vcf/genomes/gnomad.genomes.v3.1.2.hgdp_tgp.chr19.vcf.bgz"
m = pd.read_csv(f"{OUT}/meta.tsv.gz", sep="\t", low_memory=False)
meta = m.hgdp_tgp_meta.apply(lambda s: json.loads(s) if isinstance(s, str) else {})
m["region"] = meta.apply(lambda d: d.get("genetic_region")); m["pop"] = meta.apply(lambda d: d.get("population"))
eur = m[(m.region == "EUR") & (m["pop"] != "FIN") & (m.high_quality == True)].s.tolist()
print("EUR (non-FIN) samples:", len(eur), m[m.s.isin(eur)]["pop"].value_counts().to_dict(), flush=True)
def reg(code, pre):
    d = pd.read_csv(f"/root/mrdata/meta/regions/{code}.tsv.gz", sep="\t", dtype={"#CHR": str}).rename(columns={"#CHR": "CHR"})
    d = d[(d.CHR == "19") & d.POS.between(45430000, 45930000)].drop_duplicates(["POS", "REF", "ALT"])
    return d[["POS", "REF", "ALT", "rsid", f"{pre}_beta", f"{pre}_sebeta", f"{pre}_af_alt"]].rename(columns=lambda c: c.replace(pre + "_", ""))
b = reg("BMI", "UKBB"); g = reg("K11_CHOLELITH", "ukbb")
x = b.merge(g, on=["POS", "REF", "ALT"], suffixes=("_bmi", "_gal"))
for c in x.columns[3:]:
    if c not in ("rsid_bmi", "rsid_gal"): x[c] = pd.to_numeric(x[c], errors="coerce")
x = x.dropna(subset=["beta_bmi", "sebeta_bmi", "beta_gal", "sebeta_gal"])
x = x[(x.REF.str.len() == 1) & (x.ALT.str.len() == 1) & x.af_alt_gal.between(0.01, 0.99)]
x["p_bmi"] = 2 * norm.sf((x.beta_bmi / x.sebeta_bmi).abs()); x["p_gal"] = 2 * norm.sf((x.beta_gal / x.sebeta_gal).abs())
x = x[(x.p_bmi < 0.01) | (x.p_gal < 0.01) | (x.POS == 45678134)].sort_values("POS").reset_index(drop=True)
print("candidate variants:", len(x), flush=True)
vf = pysam.VariantFile(VCF); vf.subset_samples(eur)
G, keep = [], []
for i, r in x.iterrows():
    hit = None
    for rec in vf.fetch("chr19", int(r.POS) - 1, int(r.POS)):
        if rec.pos == r.POS and rec.ref == r.REF and len(rec.alts) == 1 and rec.alts[0] == r.ALT: hit = rec; break
    if hit is None: continue
    dos = np.array([sum(a for a in s["GT"] if a is not None) if None not in s["GT"] else np.nan for s in hit.samples.values()], float)
    if np.nanstd(dos) == 0: continue
    G.append(dos); keep.append(i)
    if len(keep) % 100 == 0: print(len(keep), flush=True)
G = np.array(G).T
G = np.where(np.isnan(G), np.nanmean(G, axis=0), G)
R = np.corrcoef(G, rowvar=False)
x.loc[keep].to_csv(f"{OUT}/gipr_ukb_variants.tsv", sep="\t", index=False); np.save(f"{OUT}/gipr_1kg_eur_ld.npy", R)
pd.DataFrame(R).to_csv(f"{OUT}/gipr_1kg_eur_ld.csv", index=False, header=False)
print("done", R.shape, "n_samples", G.shape[0], "min eig", np.linalg.eigvalsh(R).min())
