import pandas as pd,numpy as np
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score,brier_score_loss
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
rng=np.random.default_rng(2026)
s=pd.read_csv('Validation_screenData.csv')
m=pd.read_csv('Validation_patMeta.csv').merge(pd.read_csv('Validation_patMeta_Validation.csv'),on='patID',validate='one_to_one')
def grid_score(s,a,b,tag):
 u=s[(s.wellType=='combi')&(s.Drug1==a)&(s.Drug2==b)].groupby(['patID','Concentration1','Concentration2']).normVal.mean().rename('combo').reset_index()
 singles=s[s.wellType=='single'].groupby(['patID','Drug1','Concentration1']).normVal.mean()
 A=singles.xs(a,level='Drug1').reset_index().rename(columns={'normVal':'singleA'})
 B=singles.xs(b,level='Drug1').reset_index().rename(columns={'normVal':'singleB','Concentration1':'Concentration2'})
 z=u.merge(A,on=['patID','Concentration1'],validate='many_to_one').merge(B,on=['patID','Concentration2'],validate='many_to_one')
 print(tag,'paired matrix',z.shape,'n',z.patID.nunique(),'range',z[['singleA','singleB','combo']].min().to_dict(),z[['singleA','singleB','combo']].max().to_dict())
 assert z.groupby('patID').size().eq(25).all()
 def transform(q,clip):
    q=q.copy()
    if clip:
      for c in ['singleA','singleB','combo']:q[c]=q[c].clip(0,1)
    q['bliss_expected']=q.singleA*q.singleB
    q['bliss_excess']=q.bliss_expected-q.combo
    q['hsa_expected']=q[['singleA','singleB']].min(axis=1)
    q['hsa_excess']=q.hsa_expected-q.combo
    q['efficacy']=1-q.combo
    q['additive_efficacy']=1-q.bliss_expected
    q['best_single']=1-q.hsa_expected
    q['singleA_efficacy']=1-q.singleA;q['singleB_efficacy']=1-q.singleB
    return q
 z.to_csv(tag+'_paired_grid.csv',index=False)
 out=[]
 for clip in [True,False]:
  q=transform(z,clip)
  for pat,g in q.groupby('patID'):
   xa=sorted(g.Concentration1.unique());xb=sorted(g.Concentration2.unique())
   w1=dict(zip(xa,[.5,1,1,1,.5]));w2=dict(zip(xb,[.5,1,1,1,.5]));w=g.Concentration1.map(w1)*g.Concentration2.map(w2)
   d={k:np.average(g[k],weights=w) for k in ['bliss_excess','hsa_excess','efficacy','additive_efficacy','best_single','singleA_efficacy','singleB_efficacy']}
   out.append({'patID':pat,'clip':clip,**d})
 return pd.DataFrame(out)
primary=grid_score(s,'Daunorubicin','Cytarabin','DA')
control=grid_score(s,'Venetoclax','Acacytidine','VA')
d=primary.merge(control,on=['patID','clip'],suffixes=('_DA','_VA')).merge(m,on='patID')
d['y']=d.group.eq('Responder').astype(int)
d.to_csv('patient_scores.csv',index=False)
cols=['efficacy_DA','additive_efficacy_DA','best_single_DA','singleA_efficacy_DA','singleB_efficacy_DA','bliss_excess_DA','hsa_excess_DA','efficacy_VA','additive_efficacy_VA','bliss_excess_VA','hsa_excess_VA']
single=s[s.wellType=='single'].groupby(['patID','Drug1','Concentration1']).normVal.mean().reset_index()
single=single[~single.Drug1.isin(['Daunorubicin','Cytarabin','Venetoclax','Acacytidine'])]
generic=(1-single.groupby(['patID','Drug1']).normVal.mean().groupby('patID').mean()).rename('generic')
d=d.merge(generic,on='patID')
d.to_csv('patient_scores.csv',index=False)
auc_rows=[]
for clip,z in d.groupby('clip'):
    print('clip',clip,'n',len(z),'responders',z.y.sum())
    cs=cols+['generic']
    for k in cs:
        auc=roc_auc_score(z.y,z[k])
        bs=[]
        for _ in range(1000):
            i=np.r_[rng.choice(np.where(z.y==1)[0],z.y.sum(),True),rng.choice(np.where(z.y==0)[0],len(z)-z.y.sum(),True)]
            bs.append(roc_auc_score(z.y.iloc[i],z[k].iloc[i]))
        ci=np.quantile(bs,[.025,.975])
        p=spearmanr(z[k],z['efficacy_DA']).statistic
        auc_rows.append([clip,k,auc,*ci,p])
        print(k,round(auc,3),np.round(ci,3),'rho with combo',round(p,3))
pd.DataFrame(auc_rows,columns=['clip','score','AUROC','CI_low','CI_high','rho_DA_efficacy']).to_csv('univariate_auc.csv',index=False)
# fixed prespecified models, clip primary; matched patient folds & risk factors. No claim of treatment benefit.
z=d[d['clip']].reset_index(drop=True);z['adverse']=z.ELN22.eq('adverse').astype(int);z['favorable']=z.ELN22.eq('favorable').astype(int)
base=['AGE','BMB','adverse','favorable']
models={'clinical':base,'clinical+combo':base+['efficacy_DA'],'clinical+additive':base+['additive_efficacy_DA'],'clinical+bliss':base+['bliss_excess_DA'],'clinical+combo+bliss':base+['efficacy_DA','bliss_excess_DA'],'clinical+generic':base+['generic'],'clinical+generic+combo':base+['generic','efficacy_DA'],'clinical+unrelated_combo':base+['efficacy_VA']}
# repeat 5 folds 5 times, average per-patient predictions; report as descriptive CV not external validation
preds=[]
for seed in range(5):
 for tr,te in StratifiedKFold(5,shuffle=True,random_state=seed+11).split(z,z.y):
    for name,c in models.items():
        x=z[c].copy()
        x=x.fillna(x.iloc[tr].median()) # training only
        fit=make_pipeline(StandardScaler(),LogisticRegression(C=1)).fit(x.iloc[tr],z.y.iloc[tr])
        for j,pr in zip(te,fit.predict_proba(x.iloc[te])[:,1]):preds.append([name,z.patID.iloc[j],z.y.iloc[j],pr])
p=pd.DataFrame(preds,columns=['model','patient','y','pred']).groupby(['model','patient','y'],as_index=False).pred.mean()
p.to_csv('cv_predictions.csv',index=False)
rows=[]
for k,q in p.groupby('model'):rows.append([k,len(q),roc_auc_score(q.y,q.pred),brier_score_loss(q.y,q.pred)])
r=pd.DataFrame(rows,columns=['model','n','AUC','Brier']);r.to_csv('cv_summary.csv',index=False);print(r.round(4).to_string(index=False))
