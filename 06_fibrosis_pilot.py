import pandas as pd
from scipy.stats import spearmanr
from pathlib import Path
import urllib.request
base='https://pmc-oa-opendata.s3.amazonaws.com/'
f1='PMC11981625.1/jciinsight-10-182232-s129.xlsx'
f2='PMC10879544.1/41467_2024_45817_MOESM4_ESM.xlsx'
def get(f):
 p=Path(f.replace('/','_'))
 if not p.exists(): urllib.request.urlretrieve(base+f,p)
 return p
h=pd.read_excel(get(f1),sheet_name='Supplementary Figure 2')
h.columns=['gene','cells','collagen']
for i in [1,2]:
 a=pd.read_excel(get(f2),sheet_name=f'CRISPRi, screen {i}')[['id','neg|lfc','neg|fdr','pos|fdr']]
 a.columns=['gene',f'lfc{i}',f'negq{i}',f'posq{i}']
 h=h.merge(a,on='gene',validate='one_to_one')
h.to_csv('matched_99.csv',index=False)
print('Matched',len(h))
for cols in [('lfc1','lfc2'),('collagen','lfc1'),('collagen','lfc2')]:
 print(cols,spearmanr(h[cols[0]],h[cols[1]]))
hits=h[h.collagen<-200]
print('COL1A1 threshold <-200',len(hits))
print(hits.to_string(index=False))
print('Double positive LFC',hits[(hits.lfc1>0)&(hits.lfc2>0)].gene.tolist())
print('Double positive significant',hits[(hits.lfc1>0)&(hits.lfc2>0)&(hits.posq1<.05)&(hits.posq2<.05)].gene.tolist())
