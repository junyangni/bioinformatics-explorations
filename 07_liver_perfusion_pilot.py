import pandas as pd, numpy as np, gzip, tarfile, csv, re, io, urllib.request, urllib.parse, json, concurrent.futures
from scipy.stats import mannwhitneyu, spearmanr, wilcoxon
# Closed, biologically defined panels, selected before results. Cholangiocyte-specific genes secondary due to sparse bulk-cell abundance.
panels={'identity':['HNF4A','ALB','TTR','ASGR1'],
'glucose_lactate':['PCK1','G6PC','PC','LDHB','SLC16A1'],
'hepatocyte_bile':['ABCB11','ABCC2','ATP8B1','ABCB4','SLC10A1'],
'duct_identity':['KRT19','KRT7','EPCAM','SOX9'],
'duct_function':['CFTR','SLC4A2','AQP1']}
genes=list(set(sum(panels.values(),[])))
def get(g):
    q=urllib.parse.urlencode({'q':f'symbol:{g}','species':'human','fields':'symbol,ensembl.gene'})
    try:
      j=json.load(urllib.request.urlopen('https://mygene.info/v3/query?'+q,timeout=18))
      e=j['hits'][0]['ensembl']; return g,[z['gene'] for z in e] if isinstance(e,list) else [e['gene']]
    except Exception as ex: return g,[]
def rows(path):
    F={}
    for ln in gzip.open(path,'rt'):
      if ln.startswith('!Sample_'):
        vals=next(csv.reader([ln],delimiter='\t')); F.setdefault(vals[0],[]).append(vals[1:])
    return F
def stats(d,cohort):
    S=pd.DataFrame({k:d[v].mean(axis=1) for k,v in panels.items()})
    S['metabolic_rel']=S.glucose_lactate-S.identity
    S['bile_rel']=S.hepatocyte_bile-S.identity
    S['discordance']=S.bile_rel-S.metabolic_rel
    z=pd.concat([d[['id','time','label']],S],axis=1)
    z.to_csv(cohort+'_sample_scores.csv',index=False)
    q=z.pivot(index=['id','label'],columns='time',values=list(S.columns))
    # Fixed donor pairs for time0 and 6h
    out=pd.DataFrame({k:q[k][6]-q[k][0] for k in S}).dropna()
    out.to_csv(cohort+'_paired_deltas.csv')
    print(cohort,'paired n',out.groupby('label').size().to_dict())
    print(out.groupby('label').mean().round(3).to_string())
    for k in S:
      V=out.loc[(slice(None),'yes'),k];NV=out.loc[(slice(None),'no'),k]
      print(k,'yes/no medians',round(V.median(),3),round(NV.median(),3),'U',mannwhitneyu(V,NV,alternative='two-sided',method='exact'))
    print('corr changes',spearmanr(out.metabolic_rel,out.bile_rel))
    print('direction (bile falls AND metabolic rises)',sum((out.bile_rel<0)&(out.metabolic_rel>0)),len(out))
    return out
F=rows('GSE263614_series_matrix.txt.gz')
records=[re.match(r'(NMP_\d+), (\w+), (\w+) \[([^]]+)\]',s).groups() for s in F['!Sample_title'][0]]
meta=pd.DataFrame(records,columns=['id','time','label','sample']).set_index('sample')
meta['time']=meta.time.map({'PRE':0,'1H':1,'6H':6,'12H':12,'20H':20,'POST':99})
meta['label']=meta.label.map({'TP':'yes','NTP':'no'})
data=pd.read_csv('GSE263614_log2_normalized_counts_1.txt.gz',sep='\t',index_col=0)
print('large shape',data.shape,meta.shape,'match',len(set(meta.index)&set(data.columns)))
stats(meta.join(data.loc[genes].T), 'GSE263614')
mapping=json.load(open('ensembl_mapping.json'))
mapping['G6PC']=['ENSG00000131482'] # G6PC1 current official symbol, confirmed MyGene
print('mapping',mapping)
with open('ensembl_mapping.json','w') as f:json.dump(mapping,f,indent=2)
F=rows('GSE165568_series_matrix.txt.gz')
m=pd.DataFrame({'sample':F['!Sample_geo_accession'][0],'id':[x.split(': ')[1] for x in F['!Sample_characteristics_ch1'][0]],'label':[x.split(': ')[1] for x in F['!Sample_characteristics_ch1'][2]],'time':[int(x.split(': ')[1].split()[0]) for x in F['!Sample_characteristics_ch1'][3]]}).set_index('sample')
m['label']=m.label.map({'Viable':'yes','Nonviable':'no'})
C={}
with tarfile.open('GSE165568_RAW.tar') as tf:
 for item in tf:
  f=io.BytesIO(tf.extractfile(item).read())
  a=pd.read_csv(f,compression='gzip',sep='\t',index_col=0)
  C[item.name.split('_')[0]]=a.iloc[:,-1]
c=pd.DataFrame(C)
print('small counts shape',c.shape)
if any(not set(ids)&set(c.index) for ids in mapping.values()):
 print('missing', {g:ids for g,ids in mapping.items() if not set(ids)&set(c.index)})
 raise SystemExit('mapping incomplete')
l=np.log2(c.div(c.sum(axis=0),axis=1)*1e6+1)
lg=pd.DataFrame({g:l.loc[list(set(ids)&set(c.index))].max(axis=0) for g,ids in mapping.items()})
stats(m.join(lg),'GSE165568')
