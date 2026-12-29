import pandas as p,numpy as np
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score,average_precision_score
m=p.read_csv('meta.csv',index_col=0); f=p.read_csv('phenotypes.csv',index_col=0); x=p.read_pickle('li_rg230.pkl')
nec=[c for c in f if c.startswith('HI-HEP') and '_NEC_' in c]
m['nec']=f[nec].max(axis=1,skipna=False);m['alt']=f['CC-ALANINE_AMINO_T'];m['ast']=f['CC-ASPARTATE_AMINO'];m['expression']=x.notna().mean(axis=1)>.9;m['id']=m.index
for source,early,late in [('drugmatrix','1d','5d'),('drugmatrix','3d','5d'),('tg-gates','24h','7d'),('tg-gates','3d','7d'),('tg-gates','6h','24h')]:
 a=m[(m.data_source==source)&(m.chemical_duration==early)&m.expression]; b=m[(m.data_source==source)&(m.chemical_duration==late)&m.nec.notna()]
 c=a.merge(b,on=['dsstox_substance_id','chemical_dose'],suffixes=('_early','_late'))
 strict=c[c.alt_early.notna()&c.ast_early.notna()&c.nec_early.eq(0)&c.alt_early.between(np.log10(.8),np.log10(1.2))]
 print('longitudinal',source,early,late,len(c),'strict',len(strict),'events',(strict.nec_late>=.67).sum())
a=m[m.nec.notna()&m.alt.notna()&m.ast.notna()&m.expression].copy()
a['y']=(a.nec>=.67).astype(int);a['altnormal']=a.alt.between(np.log10(.8),np.log10(1.2))
a=a[a.y.eq(1)|a.nec.eq(0)] # exclude borderline severity
preds=[]
for train,test in [('drugmatrix','tg-gates'),('tg-gates','drugmatrix')]:
 tr=a[a.data_source==train];te=a[(a.data_source==test)&~a.dsstox_substance_id.isin(tr.dsstox_substance_id)].copy()
 print('train',train,len(tr),tr.y.sum(),'test',test,len(te),te.y.sum(),'normal subgroup',te.altnormal.sum(),te.loc[te.altnormal,'y'].sum())
 z=x.loc[tr.index];keep=z.notna().mean()>=.95
 z=x.loc[tr.index,keep].fillna(z.median()).fillna(0);zz=x.loc[te.index,keep].fillna(z.median()).fillna(0)
 for name,X,Z in [('chemistry',tr[['alt','ast']],te[['alt','ast']]),('chemistry_expr',np.column_stack([tr[['alt','ast']],z]),np.column_stack([te[['alt','ast']],zz]))]:
  model=make_pipeline(StandardScaler(),LogisticRegression(C=.01 if name=='chemistry_expr' else 1,max_iter=1000))
  model.fit(X,tr.y);te[name]=model.predict_proba(Z)[:,1]
 print('all',[(j,roc_auc_score(te.y,te[j]),average_precision_score(te.y,te[j])) for j in ['chemistry','chemistry_expr']])
 sel=te[te.altnormal];print('normal',[(j,roc_auc_score(sel.y,sel[j]),average_precision_score(sel.y,sel[j])) for j in ['chemistry','chemistry_expr']])
 # Bootstrap by DTXSID, compare AUC difference
 rng=np.random.default_rng(11)
 gs=[g.index.to_numpy() for _,g in sel.groupby('dsstox_substance_id')]
 ds=[]
 for _ in range(1000):
  ids=np.concatenate([gs[i] for i in rng.integers(0,len(gs),len(gs))]); t=sel.loc[ids]
  if t.y.nunique()==2:ds.append(roc_auc_score(t.y,t.chemistry_expr)-roc_auc_score(t.y,t.chemistry))
 print('normal AUROC improvement CI', np.percentile(ds,[2.5,50,97.5]))
 preds.append(te)
p.concat(preds).to_csv('predictions.csv')
