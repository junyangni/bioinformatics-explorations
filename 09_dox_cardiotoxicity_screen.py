import pandas as pd,numpy as np
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.linear_model import Ridge
from scipy.stats import spearmanr
from pathlib import Path
R=Path('results');R.mkdir(exist_ok=True)
a=pd.read_table('new/gene-counts-round-two.txt.gz');g=[i for i in a if i.startswith('ENSG')]
x=a.groupby(['flow_cell','conc'])[g].sum();x.index=x.index.rename(['cell_line','dosage'])
lib=x.sum(1)
t=pd.read_table('new/troponin-processed.txt');t=t.set_index(['cell_line','dosage']);assert t.index.is_unique and set(t.index)==set(x.index)
t=t.join(lib.rename('library_total'));t.to_csv(R/'metadata_qc.tsv',sep='\t')
m=pd.read_table('new/gene_map.tsv',usecols=['ID','Name']).drop_duplicates().drop_duplicates('ID').set_index('ID').Name
pan={
'NRF2':['NQO1','HMOX1','GCLC','GCLM','TXNRD1','SLC7A11'],
'p53':['CDKN1A','MDM2','GADD45A','BTG2','BBC3','BAX','DDB2'],
'glycolysis':['HK1','HK2','PFKP','ALDOA','PGK1','LDHA'],
'OXPHOS':['NDUFS1','NDUFS2','NDUFV1','SDHA','SDHB','UQCRC1','UQCRC2','COX4I1','COX5A','ATP5F1A','ATP5F1B'],
'contractility':['MYH6','MYH7','ACTC1','MYL2','MYL7','RYR2','ATP2A2','PLN','CACNA1C','SCN5A','KCNH2']}
# old annotation names fallback
pan['OXPHOS']+=['ATP5A1','ATP5B']
z=np.log2(x.div(lib,axis=0)*1e6+.5)
mapping=m.reindex(z.columns);exclude=set(m[m.isin(['TNNT1','TNNT2','TNNT3','TNNI1','TNNI2','TNNI3'])].index)
z=z.drop(columns=list(exclude.intersection(z.columns)))
sy=z.T.groupby(mapping.reindex(z.columns)).mean().T
P=pd.DataFrame({k:sy[list(set(v)&set(sy))].mean(1) for k,v in pan.items()});print('coverage',[(k,len(set(v)&set(sy)),len(v)) for k,v in pan.items()])
P.to_csv(R/'panel_scores.tsv',sep='\t');pd.DataFrame([(k,','.join(v),','.join(sorted(set(v)&set(sy)))) for k,v in pan.items()],columns=['panel','target','measured']).to_csv(R/'coverage.tsv',sep='\t',index=False)
rows=[]
for cohort in ['strict','all']:
 for low,high in [(0.625,2.5),(.625,5),(1.25,2.5),(1.25,5)]:
  ids=set(t.xs(low,level='dosage').index)&set(t.xs(0,level='dosage').index)&set(t.xs(high,level='dosage').index)
  if cohort=='strict':
   ids={i for i in ids if not t.loc[i].mismatch.any() and all(t.loc[(i,d),'library_total']>=1e7 for d in [0,low,high])}
  ids=sorted(ids);B=t.xs(0,level='dosage').loc[ids,'troponin'];L=t.xs(low,level='dosage').loc[ids,'troponin'];H=t.xs(high,level='dosage').loc[ids,'troponin'];dL=L-B
  bio=P.xs(low,level='dosage').loc[ids]-P.xs(0,level='dosage').loc[ids]
  expr=z.xs(low,level='dosage').loc[ids]-z.xs(0,level='dosage').loc[ids];baseline=P.xs(0,level='dosage').loc[ids]
  for objective,Y in [('delta',H-B),('absolute',H)]:
   for i in ids:
    train=[j for j in ids if j!=i];y=Y.loc[train]
    base=pd.DataFrame({'base':B,'low':L,'delta_low':dL}) # avoid collinearity, use 2 columns only
    opts={'troponin':base[['base','low']],'baseline_panel':baseline,'low_panel':bio,'troponin+low_panel':base[['base','low']].join(bio)}
    for label,F in opts.items():
     sc=StandardScaler().fit(F.loc[train]);r=Ridge(alpha=10).fit(sc.transform(F.loc[train]),y);yp=r.predict(sc.transform(F.loc[[i]]))[0];rows.append([cohort,low,high,objective,i,label,Y.loc[i],yp])
    # PCA genes: select expression variance only on training donors then train PCA
    X=expr.loc[train].to_numpy();Xt=expr.loc[[i]].to_numpy()
    ix=np.argsort(X.var(0))[-2000:];X=X[:,ix];Xt=Xt[:,ix]
    pca=PCA(n_components=5,svd_solver='randomized',random_state=21).fit(X)
    U=pd.DataFrame(pca.transform(X),index=train);V=pd.DataFrame(pca.transform(Xt),index=[i]);F=pd.concat([U,V]).rename(columns=str)
    for label,W in [('low_PCA',F),('troponin+low_PCA',base[['base','low']].join(F))]:
     sc=StandardScaler().fit(W.loc[train]);r=Ridge(alpha=10).fit(sc.transform(W.loc[train]),y);yp=r.predict(sc.transform(W.loc[[i]]))[0];rows.append([cohort,low,high,objective,i,label,Y.loc[i],yp])
    rows.append([cohort,low,high,objective,i,'mean',Y.loc[i],y.mean()])
pred=pd.DataFrame(rows,columns=['cohort','low','high','target','donor','model','obs','pred']);pred['AE']=abs(pred.obs-pred.pred);pred.to_csv(R/'predictions.tsv',sep='\t',index=False)
s=pred.groupby(['cohort','low','high','target','model']).apply(lambda v:pd.Series({'n':len(v),'MAE':v.AE.mean(),'rho':spearmanr(v.obs,v.pred).statistic}),include_groups=False).reset_index();s.to_csv(R/'summary.tsv',sep='\t',index=False)
print(s.query("cohort=='strict' and target=='delta'").round(3).to_string(index=False))
# primary paired error difference versus troponin baseline
q=pred.query("cohort=='strict' and low==.625 and high==2.5 and target=='delta'").pivot(index='donor',columns='model',values='AE');rng=np.random.default_rng(12029)
for k in ['troponin+low_panel','troponin+low_PCA']:
 d=q[k]-q.troponin;boot=rng.choice(d,(10000,len(d))).mean(1);print(k,d.mean(),np.quantile(boot,[.025,.975]))
