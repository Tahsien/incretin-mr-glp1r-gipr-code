import json,math,pandas as pd,numpy as np
R='confirmatory'; O='confirmatory'
d=json.load(open(f'{R}/faers_counts_raw.json'))
c=dict(l.strip().split('=') for l in open(f'{O}/faers_comparator_temporal_counts.txt') if '=' in l); c={k:int(v) for k,v in c.items()}
Ncl=d['N_class_v2']; Ncp=c['N_comp']
def ror(a,n1,b,n2):
    r=(a/(n1-a))/(b/(n2-b)); se=math.sqrt(1/a+1/(n1-a)+1/b+1/(n2-b)); return r,r*math.exp(-1.96*se),r*math.exp(1.96*se)
g=pd.read_csv(f'{R}/G2_faers_triangulation.csv')
rows=[]
for _,x in g.iterrows():
    a=d['Ac_'+x.code]; b=c['C_'+x.code]; r,l,u=ror(a,Ncl,b,Ncp)
    rows.append(dict(code=x.code,outcome=x.outcome,a_class=a,c_comp=b,ROR_all=x.ROR_class,ROR_all_l=x.lci_class,ROR_all_u=x.uci_class,ROR_ac=r,ROR_ac_l=l,ROR_ac_u=u,signal_ac=l>1 and a>=3))
ac=pd.DataFrame(rows); ac.to_csv(f'{O}/R1_active_comparator.csv',index=False); print(ac[['code','a_class','c_comp','ROR_all','ROR_ac','ROR_ac_l','ROR_ac_u','signal_ac']].round(2).to_string())
# NAION temporal: class vs all other reports
t=[]
for p in ['pre','post']:
    a=c[f'T_{p}_A'];n1=c[f'T_{p}_Nclass'];E=c[f'T_{p}_E'];N=c[f'T_{p}_N']
    r,l,u=ror(a,n1,E-a,N-n1); t.append(dict(period=p,a=a,Nclass=n1,E=E,N=N,share_class=a/E,ROR=r,l=l,u=u))
t=pd.DataFrame(t); t.to_csv(f'{O}/R2_naion_temporal.csv',index=False); print(t.round(3).to_string())
# scaled MDOR, replication-only
A=pd.read_csv(f'{R}/A_replication.csv')
bT=abs(A[(A.gene=='GLP1R')&(A.code=='T2D')].b_all.iloc[0]); print('bT2D',bT)
bTg=abs(A[(A.gene=='GIPR')&(A.code=='T2D')].b_all.iloc[0]) if ((A.gene=='GIPR')&(A.code=='T2D')).any() else None; print('GIPR bT2D',bTg)
A['MDOR_allele']=np.exp(2.80*A.se_all)
A['MDOR_drug']=np.where(A.gene=='GLP1R',np.exp(2.80*A.se_all/bT),np.nan)
A[['gene','code','outcome','or_all','lci_all','uci_all','se_all','MDOR_allele','MDOR_drug','or_rep','lci_rep','uci_rep','p_rep','k_rep','i2_all']].to_csv(f'{O}/R3_mdor_rep.csv',index=False)
print(A[['gene','code','or_all','MDOR_allele','MDOR_drug','or_rep','lci_rep','uci_rep','p_rep']].round(3).to_string())
I=pd.read_csv(f'{R}/F2_instruments.csv'); print(I.groupby(['gene','exposure']).F.agg(['count','min','max']).round(0))
P=pd.read_csv(f'{R}/F2_per_cohort.csv'); print(P[['gene','exposure','outcome','cohort','nsnp','OR','lci','uci','p','Q_p']].round(3).to_string())
