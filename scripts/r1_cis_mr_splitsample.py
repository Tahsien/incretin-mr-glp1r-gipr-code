"""Revision 1 (R3.2d): winner's-curse-free scaled cis-MR.
Instruments are those selected in F2 (p<5e-8 in the selection cohort, clumped r2<0.1 in 1KG EUR, F>10).
Exposure weights are re-estimated in an independent cohort (not the selection cohort), and outcomes are taken from a third,
non-overlapping cohort:
  GLP1R: select MVP EUR (T2D) -> weights UKB T2D -> outcomes FinnGen R12 ; weights FinnGen T2D -> outcomes UKB
  GIPR : select UKB (BMI)     -> weights FinnGen BMI -> outcomes MVP EUR
         select FinnGen (BMI) -> weights UKB BMI     -> outcomes MVP EUR
IVW with multiplicative random effects (SE x max(1, sqrt(Q/(k-1)))), estimates per unit LOWER exposure (drug direction),
then fixed-effect meta-analysis across designs. The original (selection = weighting cohort) estimates are recomputed alongside."""
import numpy as np, pandas as pd, os
from scipy.stats import norm, chi2
REPO="/home/claude/incretin-mr-glp1r-gipr"; R=f"{REPO}/data/regions"
ins=pd.read_csv(f"{REPO}/confirmatory/F2_instruments.csv")
def reg(code):
    d=pd.read_csv(f"{R}/{code}.tsv.gz",sep="\t",dtype={"#CHR":str}).rename(columns={"#CHR":"CHR"})
    d["SNP"]=d.CHR+":"+d.POS.astype(str)+":"+d.REF+":"+d.ALT
    return d.drop_duplicates("SNP").set_index("SNP")
num=lambda s:pd.to_numeric(s,errors="coerce")
PRE={"FinnGen R12":["fg","FINNGEN"],"UKB":["ukbb","UKBB"],"MVP EUR":["MVP_EUR"]}
def col(d,coh):
    for p in PRE[coh]:
        if f"{p}_beta" in d.columns: return num(d[f"{p}_beta"]),num(d[f"{p}_sebeta"])
    return None,None
SD={"UKB":4.62,"FinnGen R12":5.21}  # BMI SD (kg/m2) used to scale BMI betas per SD, as in F2
def ivw(bx,sx,by,sy):
    w=bx**2/sy**2; b=np.sum(bx*by/sy**2)/np.sum(w); se=1/np.sqrt(np.sum(w)); k=len(bx)
    Q=np.sum((by-b*bx)**2/sy**2) if k>1 else 0.0; phi=max(1,Q/(k-1)) if k>1 else 1
    return b,se*np.sqrt(phi),k,(chi2.sf(Q,k-1) if k>1 else np.nan)
designs=[("GLP1R","T2D (MVP_EUR)","T2D","UKB","FinnGen R12"),("GLP1R","T2D (MVP_EUR)","T2D","FinnGen R12","UKB"),
         ("GIPR","BMI (UKBB)","BMI","FinnGen R12","MVP EUR"),("GIPR","BMI (FINNGEN)","BMI","UKB","MVP EUR")]
orig=[("GLP1R","T2D (MVP_EUR)","T2D","MVP EUR","FinnGen R12"),("GLP1R","T2D (MVP_EUR)","T2D","MVP EUR","UKB"),
      ("GIPR","BMI (UKBB)","BMI","UKB","FinnGen R12"),("GIPR","BMI (UKBB)","BMI","UKB","MVP EUR"),("GIPR","BMI (FINNGEN)","BMI","FinnGen R12","UKB")]
ends=list(dict.fromkeys([l.strip() for l in open(f"{REPO}/data/meta/endpoints.txt") if l.strip()]))+["T2D","E4_OBESITY","G6_SLEEPAPNO"]
cache={}
def get(code):
    if code not in cache and os.path.exists(f"{R}/{code}.tsv.gz"): cache[code]=reg(code)
    return cache.get(code)
rows=[]; wrows=[]
for scheme,des in [("split-sample",designs),("original",orig)]:
  for gene,expo,ecode,wc,oc in des:
    I=ins[(ins.gene==gene)&(ins.exposure==expo)]
    E=get(ecode); bxw,sxw=col(E.loc[E.index.intersection(I.SNP)],wc)
    sc=SD.get(wc,1.0) if ecode=="BMI" else 1.0
    bxw=bxw/sc; sxw=sxw/sc
    sign=np.sign(-bxw)   # orient each SNP to the exposure-lowering allele in the WEIGHTING cohort
    for snp in bxw.index: wrows.append(dict(scheme=scheme,gene=gene,selection=expo,weights=wc,snp=snp,bx=abs(bxw[snp]),sx=sxw[snp],F=(bxw[snp]/sxw[snp])**2))
    for code in dict.fromkeys(ends):
        O=get(code)
        if O is None: continue
        by,sy=col(O.loc[O.index.intersection(bxw.index)],oc)
        if by is None: continue
        m=pd.DataFrame({"bx":bxw,"sx":sxw,"sign":sign}).join(pd.DataFrame({"by":by,"sy":sy}),how="inner").dropna()
        if len(m)==0: continue
        bx=(m.bx*m.sign).values; byy=(m.by*m.sign).values; b,se,k,qp=ivw(bx,m.sx.values,byy,m.sy.values)
        rows.append(dict(scheme=scheme,gene=gene,selection=expo,weights=wc,outcome_cohort=oc,outcome=code,nsnp=k,b=-b,se=se,Q_p=qp))
pc=pd.DataFrame(rows); pc["OR"]=np.exp(pc.b); pc["lci"]=np.exp(pc.b-1.96*pc.se); pc["uci"]=np.exp(pc.b+1.96*pc.se); pc["p"]=2*norm.sf(abs(pc.b/pc.se))
def meta(g):
    w=1/g.se**2; b=np.sum(w*g.b)/np.sum(w); s=np.sqrt(1/np.sum(w))
    return pd.Series(dict(k=len(g),designs="; ".join(g.weights+"->"+g.outcome_cohort),nsnp=",".join(g.nsnp.astype(str)),OR=np.exp(b),lci=np.exp(b-1.96*s),uci=np.exp(b+1.96*s),p=2*norm.sf(abs(b/s))))
mt=pc.groupby(["scheme","gene","outcome"]).apply(meta).reset_index()
ctrl=["T2D","E4_OBESITY","G6_SLEEPAPNO"]
from statsmodels.stats.multitest import multipletests
mt["q"]=np.nan
for (s,g),idx in mt[~mt.outcome.isin(ctrl)].groupby(["scheme","gene"]).groups.items():
    mt.loc[idx,"q"]=multipletests(mt.loc[idx,"p"],method="fdr_bh")[1]
os.makedirs(f"{REPO}/revision1/results",exist_ok=True)
pc.to_csv(f"{REPO}/revision1/results/R5_cis_mr_split_per_design.csv",index=False)
mt.to_csv(f"{REPO}/revision1/results/R5_cis_mr_split_meta.csv",index=False)
pd.DataFrame(wrows).to_csv(f"{REPO}/revision1/results/R5_cis_mr_split_weights.csv",index=False)
pd.set_option("display.width",220)
print(pd.DataFrame(wrows).round(4).to_string())
print(mt.round(3).sort_values(["gene","scheme","p"]).to_string())
