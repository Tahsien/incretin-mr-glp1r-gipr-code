"""Revision 1 (R3.1, R4.4): dense, unfiltered LD for the full GIPR window (rs1800437 +/- 500 kb, GRCh38 45,178,134-46,178,134).
Variants: biallelic SNVs with UK Biobank BMI and cholelithiasis summary statistics (FinnGen R12 meta files, UKBB columns),
MAF >= 1% in UK Biobank, no p-value filter. LD: gnomAD v3.1.2 HGDP+1KG, non-Finnish European high-quality samples (n=673)."""
import os, json, numpy as np, pandas as pd, pysam
from scipy.stats import norm
os.environ.setdefault("CURL_CA_BUNDLE", "/root/.ccr/ca-bundle.crt")
OUT="/root/mrdata/ldref"; REPO="/home/claude/incretin-mr-glp1r-gipr"
VCF="https://storage.googleapis.com/gcp-public-data--gnomad/release/3.1.2/vcf/genomes/gnomad.genomes.v3.1.2.hgdp_tgp.chr19.vcf.bgz"
LO,HI=45178134,46178134
m=pd.read_csv(f"{OUT}/meta.tsv.gz",sep="\t",low_memory=False)
meta=m.hgdp_tgp_meta.apply(lambda s: json.loads(s) if isinstance(s,str) else {})
m["region"]=meta.apply(lambda d:d.get("genetic_region")); m["pop"]=meta.apply(lambda d:d.get("population"))
eur=m[(m.region=="EUR")&(m["pop"]!="FIN")&(m.high_quality==True)].s.tolist(); print("EUR samples",len(eur),flush=True)
def reg(code,pre):
    d=pd.read_csv(f"{REPO}/data/regions/{code}.tsv.gz",sep="\t",dtype={"#CHR":str}).rename(columns={"#CHR":"CHR"})
    d=d[(d.CHR=="19")&d.POS.between(LO,HI)].drop_duplicates(["POS","REF","ALT"])
    return d[["POS","REF","ALT","rsid",f"{pre}_beta",f"{pre}_sebeta",f"{pre}_af_alt"]].rename(columns=lambda c:c.replace(pre+"_",""))
x=reg("BMI","UKBB").merge(reg("K11_CHOLELITH","ukbb"),on=["POS","REF","ALT"],suffixes=("_bmi","_gal"))
for c in ["beta_bmi","sebeta_bmi","af_alt_bmi","beta_gal","sebeta_gal","af_alt_gal"]: x[c]=pd.to_numeric(x[c],errors="coerce")
x=x.dropna(subset=["beta_bmi","sebeta_bmi","beta_gal","sebeta_gal"])
x=x[(x.REF.str.len()==1)&(x.ALT.str.len()==1)&x.af_alt_gal.between(0.01,0.99)].sort_values("POS").reset_index(drop=True)
x["p_bmi"]=2*norm.sf((x.beta_bmi/x.sebeta_bmi).abs()); x["p_gal"]=2*norm.sf((x.beta_gal/x.sebeta_gal).abs())
print("candidate variants (no p filter):",len(x),flush=True)
key={(r.POS,r.REF,r.ALT):i for i,r in x.iterrows()}
vf=pysam.VariantFile(VCF); vf.subset_samples(eur)
G={}
for n,rec in enumerate(vf.fetch("chr19",LO-1,HI)):
    if len(rec.alts)!=1: continue
    i=key.get((rec.pos,rec.ref,rec.alts[0]))
    if i is None: continue
    dos=np.array([sum(a for a in s["GT"] if a is not None) if None not in s["GT"] else np.nan for s in rec.samples.values()],float)
    if np.nanstd(dos)==0: continue
    G[i]=dos
    if len(G)%500==0: print(len(G),flush=True)
keep=sorted(G); M=np.array([G[i] for i in keep]).T
M=np.where(np.isnan(M),np.nanmean(M,axis=0),M)
af=M.mean(0)/2; ok=(af>=0.005)&(af<=0.995)   # drop variants monomorphic/near-monomorphic in the reference
keep=[k for k,o in zip(keep,ok) if o]; M=M[:,ok]
R=np.corrcoef(M,rowvar=False)
x.loc[keep].to_csv(f"{OUT}/gipr_dense_variants.tsv",sep="\t",index=False); np.save(f"{OUT}/gipr_dense_ld.npy",R)
pd.DataFrame(R).to_csv(f"{OUT}/gipr_dense_ld.csv.gz",index=False,header=False,float_format="%.5f")
print("done",R.shape,"samples",M.shape[0],"min eig",np.linalg.eigvalsh(R).min())
