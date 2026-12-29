import numpy as np,pandas as pd
from sklearn.model_selection import LeaveOneOut
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from scipy.stats import spearmanr
# Frozen biological marker panels. Counts log2 CPM; no external reference.
PANELS={'cilia':['FOXJ1','RFX3','TPPP3','PIFO','CAPS','DNAH5','DNAI1','CCDC39'],
        'neutrophil':['S100A8','S100A9','MPO','ELANE','FCGR3B','CXCL8','IL1B','CSF3R']}
# Endpoint data published Fig S5A, joined to the Table1 patient id using *both* visible baseline outcomes:
a=pd.read_excel('jci.insight.196018.sdt1.xlsx',sheet_name='detailed demographics',header=1)
a=a.loc[a.ppFEV1.notna()].copy()
a=a.rename(columns={'Study Participant ID':'id','ppFEV1':'F0','% Sinus Opacification':'S0'})
b=pd.read_excel('jci.insight.196018.sdval.xlsx',sheet_name='Figure S5A',header=None,skiprows=2)
b.columns=['S0','S6','S24','F0','F6','F24']
assert len(a)==len(b)==30
# Round reported %SO to printed 2 decimal places. No ordering assumptions.
for z in [a,b]: 
 z['S0']=z.S0.round(2)
 assert not z.duplicated(['S0','F0']).any()
m=a.merge(b,on=['S0','F0'],how='inner',validate='1:1')
assert len(m)==30
# Explicit exclusion: patient 5 lung transplantation during 6m→2y.
m=m[m.id!=5]
m.to_csv('clinical_linkage.csv',index=False)
d=pd.read_csv('GSE306517_summarized_counts.tsv.gz',sep='\t')
d['id']=d.patient.str.replace('patient_','',regex=False).astype(int)
d=d.drop(columns='patient').set_index(['id','condition'])
print('count rows, shape',d.shape,'duplicates',d.index.duplicated().sum())
print('missing genes',{g for gs in PANELS.values() for g in gs if g not in d})
# MPO and ELANE absent from released matrix; omit missing genes before seeing endpoints.
PANELS={p:[g for g in gs if g in d] for p,gs in PANELS.items()}
L=np.log2(d.div(d.sum(axis=1),axis=0)*1e6+1)
P=pd.DataFrame({p:L[gs].mean(axis=1) for p,gs in PANELS.items()}).unstack()
for p in PANELS:
 m=m.merge((P[p]['6M']-P[p]['BL']).rename(p+'_d06'),left_on='id',right_index=True)
cols=['S0','S6','S24','F0','F6','F24','cilia_d06','neutrophil_d06']
m=m.dropna(subset=cols).copy()
m['F_d624']=m.F24-m.F6
m['S_d624']=m.S24-m.S6
m.to_csv('analysis_complete.csv',index=False)
print('n complete all',len(m),m.id.tolist())
clinical=['F0','F6','S0','S6']
both=clinical+['cilia_d06','neutrophil_d06']
# Compare fixed alpha=4 ridge, feature scaling fitted only in training folds, no parameter tuning.
def cv(cols,y):
 X=m[cols].values; pred=np.full(len(X),np.nan)
 for train,test in LeaveOneOut().split(X):
  sc=StandardScaler().fit(X[train]); Xtr=sc.transform(X[train]); Xte=sc.transform(X[test])
  pred[test]=Ridge(alpha=4.0).fit(Xtr,y[train]).predict(Xte)
 return pred
for ep in ['F_d624','S_d624']:
 y=m[ep].to_numpy()
 print('EP',ep,'mean',y.mean(),'median',np.median(y),'sd',y.std())
 for p in ['cilia_d06','neutrophil_d06']:
  print('unadjusted correlation',p,spearmanr(m[p],y))
 for name,cols2 in [('clinical_only',clinical),('clinical_plus_genes',both)]:
  pred=cv(cols2,y); m[ep+'_'+name]=pred
  print(name,'RMSE',np.sqrt(np.mean((y-pred)**2)),'MAE',np.mean(abs(y-pred)),'rho',spearmanr(y,pred).statistic)
m.to_csv('predictions.csv',index=False)
