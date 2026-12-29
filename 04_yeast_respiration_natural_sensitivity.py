import numpy as np,pandas as pd
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import squareform
from scipy.linalg import eigh
from scipy.stats import spearmanr
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import LeaveOneGroupOut
from numpy.linalg import lstsq
resp='COX4 COX5A COX6 COX7 COX8 COX9 QCR2 QCR7 QCR8 CYC1 CYT1 SDH1 SDH2 SDH3 SDH4'.split()
gly='PGK1 PDC1 TDH3 CDC19'.split()
g=pd.read_csv('gene_mapping.csv')
d=pd.read_csv('natural_panel.csv',usecols=['systematic_name','Strain','tpm']).merge(g,left_on='systematic_name',right_on='GeneID',validate='m:1')
print('panel rows',len(d),'strain n',d.Strain.nunique(),'duplicates',d.duplicated(['Strain','Gene']).sum())
assert not d.duplicated(['Strain','Gene']).any()
x=d.pivot(index='Strain',columns='Gene',values='tpm')
x=x.dropna(subset=resp+gly)
X=pd.DataFrame({'resp':np.log2(x[resp]+1).mean(axis=1),'gly':np.log2(x[gly]+1).mean(axis=1)})
p=pd.read_csv('natural_phenotype.gz',sep='\t',index_col=0)
p=p[['YPGLYCEROL','YPGALACTOSE','YPETHANOL','YPACETATE']].dropna(subset=['YPGLYCEROL','YPGALACTOSE'])
Y=X.join(p,how='inner');Y['contrast']=Y.YPGLYCEROL-Y.YPGALACTOSE
D=pd.read_csv('natural_distance.gz',sep='\t',index_col=0)
Y=Y.loc[Y.index.intersection(D.index).intersection(D.columns)].copy()
D=D.loc[Y.index,Y.index]; A=D.to_numpy(float); A=(A+A.T)/2;np.fill_diagonal(A,0)
# Define 12 clusters before outcome modelling, using genetic distances only.
group=fcluster(linkage(squareform(A),method='average'),12,criterion='maxclust')
Y['cluster']=group
# Classical MDS controls broad genetic relatedness; use 10 axes, positive eigenvalues only.
A2=A*A; G=-.5*(A2-A2.mean(axis=0)[None,:]-A2.mean(axis=1)[:,None]+A2.mean())
w,V=eigh(G,subset_by_index=(len(Y)-10,len(Y)-1))
Z=V*np.sqrt(np.maximum(w,0))
for k in range(10):Y[f'PC{k}']=Z[:,k]
print('matched n',len(Y),'clusters',Y.cluster.value_counts().to_dict())
print('unadjusted rho',spearmanr(Y.resp,Y.contrast))
for k in ['YPGLYCEROL','YPGALACTOSE','YPETHANOL','YPACETATE']:
 t=Y[['resp',k]].dropna();print('raw',k,spearmanr(t.resp,t[k]))
base=[f'PC{k}' for k in range(10)]+['gly']
feat=base+['resp']
# OLS coefficient for respiration after ancestry+glycolytic control, in growth-ratio units / SD respiratory expression.
A=StandardScaler().fit_transform(Y[feat]);A=np.column_stack([np.ones(len(A)),A]); y=Y.contrast.to_numpy();beta=lstsq(A,y,rcond=None)[0][-1]
print('beta per SD respiration',beta)
rng=np.random.default_rng(290126); groups=np.unique(group); bs=[]
for _ in range(2000):
 gs=rng.choice(groups,len(groups),replace=True); idx=np.concatenate([np.flatnonzero(group==g) for g in gs]);bs.append(lstsq(A[idx],y[idx],rcond=None)[0][-1])
print('cluster bootstrap 95',np.quantile(bs,[.025,.975]))
# No random-strain split; hold complete genetic clusters out.
for cols in [base,feat]:
 vals=Y[cols].values; out=np.full(len(Y),np.nan)
 for tr,te in LeaveOneGroupOut().split(vals,y,group):
  s=StandardScaler().fit(vals[tr]);out[te]=Ridge(alpha=5).fit(s.transform(vals[tr]),y[tr]).predict(s.transform(vals[te]))
 print(len(cols),'LOCO MAE',np.abs(y-out).mean(),'RMSE',np.sqrt(np.mean((y-out)**2)), 'cluster-equal MAE',pd.DataFrame({'g':group,'error':abs(y-out)}).groupby('g').error.mean().mean())
 Y['prediction_'+str(len(cols))]=out
Y.to_csv('natural_analysis_sensitivity.csv')
