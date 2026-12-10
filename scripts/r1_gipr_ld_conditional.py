"""Revision 1 (R3.1b): LD between rs1800437 and the gallstone lead rs12976390 (1KG EUR, n=673) and approximate conditional
estimates (COJO-style, two-SNP joint model from summary statistics) for rs1800437 on cholelithiasis and BMI given rs12976390,
in UK Biobank and FinnGen R12. Joint model: b_joint = (D^-1/2 R D^-1/2)^-1-type solution using z-scores:
z1|2 = (z1 - r z2)/sqrt(1 - r^2); beta1|2 = z1|2 * se1 (se inflated by 1/sqrt(1-r^2))."""
import numpy as np, pandas as pd
REPO="/home/claude/incretin-mr-glp1r-gipr"
v=pd.read_csv("/root/mrdata/ldref/gipr_dense_variants.tsv",sep="\t"); R=np.load("/root/mrdata/ldref/gipr_dense_ld.npy")
i1=v.index[v.POS==45678134][0]; i2=v.index[v.rsid_gal=="rs12976390"][0]
r=R[i1,i2]; print("rs1800437 pos",v.POS[i1],"rs12976390 pos",v.POS[i2],"distance kb",(v.POS[i2]-v.POS[i1])/1e3,"r",round(r,4),"r2",round(r*r,4))
def reg(code):
    d=pd.read_csv(f"{REPO}/data/regions/{code}.tsv.gz",sep="\t",dtype={"#CHR":str}); return d[(d["#CHR"]=="19")]
rows=[]
for code,lab in [("K11_CHOLELITH","Cholelithiasis"),("BMI","BMI")]:
    d=reg(code)
    a=d[d.POS==45678134].iloc[0]; b=d[d.POS==v.POS[i2]].iloc[0]
    for pre in ["FINNGEN","fg","UKBB","ukbb","MVP_EUR"]:
        if f"{pre}_beta" not in d.columns: continue
        b1,s1,b2,s2=[pd.to_numeric(x,errors="coerce") for x in (a[f"{pre}_beta"],a[f"{pre}_sebeta"],b[f"{pre}_beta"],b[f"{pre}_sebeta"])]
        if np.isnan([b1,s1,b2,s2]).any(): continue
        # align: both relative to ALT allele in the file; LD r computed on ALT dosages in the reference with the same REF/ALT
        z1,z2=b1/s1,b2/s2; z12=(z1-r*z2)/np.sqrt(1-r*r); se12=s1/np.sqrt(1-r*r); b12=z12*se12
        rows.append(dict(trait=lab,cohort=pre,rs1800437_beta=b1,rs1800437_se=s1,rs12976390_beta=b2,rs12976390_se=s2,r=r,cond_beta=b12,cond_se=se12,
                         OR_marg=np.exp(b1) if lab!="BMI" else np.nan,OR_cond=np.exp(b12) if lab!="BMI" else np.nan,
                         lci_cond=np.exp(b12-1.96*se12) if lab!="BMI" else np.nan,uci_cond=np.exp(b12+1.96*se12) if lab!="BMI" else np.nan,
                         z_marg=z1,z_cond=z12))
out=pd.DataFrame(rows); out.to_csv(f"{REPO}/revision1/results/R7_gipr_ld_conditional.csv",index=False)
pd.set_option("display.width",220); print(out.round(4).to_string())
print("OR per ALT (C) allele of rs1800437 = exp(beta); C is the BMI-lowering allele")
