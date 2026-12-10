# Revision 1 (R2.3a): LD (1KG/HGDP non-Finnish EUR, n=673) between rs1800437 and GWAS Catalog gallstone/cholecystitis
# lead variants in chr19:45.2-46.2 Mb (GRCh38), plus UKB gallstone association at each. Catalog entries looked up 11 Dec 2026.
import pandas as pd, numpy as np
v = pd.read_csv('/root/mrdata/ldref/gipr_dense_variants.tsv', sep='\t'); R = np.load('/root/mrdata/ldref/gipr_dense_ld.npy')
cat = [('rs35560038',45671788,'GIPR','cholelithiasis','37965154'),('rs10423928',45679046,'GIPR','gallstones','37705021'),
       ('rs7257321',45721299,'FBXO46','gallstones','37705021'),('rs36120341',45721713,'FBXO46','gallstones','37705021; 37965154'),
       ('rs74821481',45816783,'SYMPK','cholelithiasis','34594039'),('rs34851490',45881296,'FOXA3/IRF2BP1','gallstones','30504769; 37965154'),
       ('rs34255979',45881572,'FOXA3/IRF2BP1','gallstones','34651315'),('rs12976390',45893249,'MYPOP','(our gallstone CS lead)','--'),
       ('rs8105375',45894273,'MYPOP','cholecystitis','37965154')]
i0 = int(np.where(v.POS == 45678134)[0][0]); j_lead = int(np.where(v.POS == 45893249)[0][0])
rows = []
for rs, pos, gene, trait, pmid in cat:
    w = np.where(v.POS == pos)[0]
    if len(w) == 0: rows.append(dict(rsid=rs, pos=pos, gene=gene, catalog_trait=trait, pmid=pmid, in_panel=False)); continue
    j = int(w[0]); x = v.iloc[j]
    rows.append(dict(rsid=rs, pos=pos, gene=gene, catalog_trait=trait, pmid=pmid, in_panel=True,
                     r_with_rs1800437=R[i0, j], r2_with_rs1800437=R[i0, j]**2, r2_with_rs12976390=R[j_lead, j]**2,
                     ukb_gal_beta=x.beta_gal, ukb_gal_p=x.p_gal, ukb_bmi_p=x.p_bmi))
out = pd.DataFrame(rows); out.to_csv('revision1/results/R11_gipr_region_catalog_ld.csv', index=False)
print(out.round(4).to_string())
