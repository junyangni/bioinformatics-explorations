import pandas as pd,numpy as np,re
from sklearn.model_selection import KFold
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.metrics import mean_absolute_error
from scipy.stats import spearmanr
key=lambda s:re.sub('[^a-zA-Z0-9]','',s).lower()
X={k:pd.read_csv('primary_'+k+'.csv.gz',index_col=0).T for k in ['control','delta']}
E={k:pd.read_csv('external_'+k+'.csv.gz',index_col=0).T for k in X}
Y=pd.read_csv('primary_phenotype_deltas.csv',index_col=0);Z=pd.read_csv('external_phenotype_deltas.csv',index_col=0)
p=pd.read_csv('allPhenotypesNormalised.txt',sep='\t');p['key']=p.Accession.map(key);p=p[p.Treatment=='C'].set_index('key')
B=np.log2(p[['LeafAreaMaturity','RosetteArea','PavementCellArea','PavementCellNumber','LeafAreaProliferation']])
l2=pd.read_csv('leaf3_normalised.txt',sep='\t');r2=pd.read_csv('rosetteArea_normalised.txt',sep='\t');y2=pd.read_csv('cellularData_normalised.txt',sep='\t')
def base(f,c,n):
    z=f[f.treatment=='C'].copy();z.index=z.genotype.map(key);return np.log2(z[c]).rename(n)
C=pd.concat([base(l2,'leaf3_maturity','LeafAreaMaturity'),base(r2[r2.DAS==21],'areaMm','RosetteArea'),base(y2,'pavArea','PavementCellArea'),base(y2,'pavNumber','PavementCellNumber'),base(l2,'leaf3_trAn-1sition','LeafAreaProliferation')],axis=1)
def predictor(xtrain,xval,btrain,bval,ytrain,k,alpha):
    # baseline fitted on training genotypes; learn RNA features only from residual phenotype in training fold.
    bt=btrain.to_numpy().reshape(-1,1);bv=bval.to_numpy().reshape(-1,1)
    base=make_pipeline(StandardScaler(),Ridge(alpha=10)).fit(bt,ytrain)
    p0=base.predict(bt);p1=base.predict(bv);res=ytrain.to_numpy()-p0
    if k==0:return p1
    a=xtrain.to_numpy()
    a=a-a.mean(axis=0);var=np.sqrt((a*a).sum(axis=0))*np.linalg.norm(res-res.mean())
    corr=np.abs(a.T@(res-res.mean()))/np.maximum(var,1e-10)
    sel=np.argsort(corr)[-k:]
    scaler=StandardScaler().fit(xtrain.iloc[:,sel]);at=scaler.transform(xtrain.iloc[:,sel]);av=scaler.transform(xval.iloc[:,sel])
    model=Ridge(alpha=alpha).fit(at,res)
    return p1+model.predict(av)
def tune(train,x,b,y,seed):
    params=[(0,10),(30,10),(30,100),(150,10),(150,100),(500,100),(500,1000)]
    split=list(KFold(4,shuffle=True,random_state=seed).split(train));loss=[]
    for k,a in params:
        pred=[]
        for tr,te in split:
            ti=train[tr];vi=train[te]
            yh=predictor(x.loc[ti],x.loc[vi],b.loc[ti],b.loc[vi],y.loc[ti],k,a)
            pred.extend(np.abs(yh-y.loc[vi].to_numpy()))
        loss.append(np.mean(pred))
    return params[int(np.argmin(loss))]
out=[];params=[]
for trait in B:
    ids=np.array(sorted(set(X['delta'].index)&set(Y[trait].dropna().index)&set(B[trait].dropna().index)))
    y=Y[trait];b=B[trait]
    ext=np.array(sorted(set(E['delta'].index)&set(Z[trait].dropna().index)&set(C[trait].dropna().index)))
    print(trait,len(ids),len(ext),flush=True)
    for i,(tr,te) in enumerate(KFold(5,shuffle=True,random_state=14).split(ids)):
        ti=ids[tr];vi=ids[te]
        for mode in ['baseline','control','delta']:
            k,a=(0,10) if mode=='baseline' else tune(ti,X[mode],b,y,i+19)
            x=X['delta'] if mode=='baseline' else X[mode]
            yh=predictor(x.loc[ti],x.loc[vi],b.loc[ti],b.loc[vi],y.loc[ti],k,a)
            params.append(['primary_CV',trait,mode,i,k,a])
            out.extend([['primary_CV',trait,mode,j,y.loc[j],q] for j,q in zip(vi,yh)])
    ti=np.array([i for i in ids if i not in ext])
    for mode in ['baseline','control','delta']:
        k,a=(0,10) if mode=='baseline' else tune(ti,X[mode],b,y,57)
        x=X['delta'] if mode=='baseline' else X[mode];e=E['delta'] if mode=='baseline' else E[mode]
        yh=predictor(x.loc[ti],e.loc[ext],b.loc[ti],C.loc[ext,trait],y.loc[ti],k,a)
        params.append(['external',trait,mode,0,k,a])
        out.extend([['external',trait,mode,j,Z.loc[j,trait],q] for j,q in zip(ext,yh)])
d=pd.DataFrame(out,columns=['study','trait','mode','genotype','outcome','prediction']);d.to_csv('nested_predictions.csv',index=False)
pd.DataFrame(params,columns=['study','trait','mode','fold','n_feature','alpha']).to_csv('nested_params.csv',index=False)
r=[]
for (study,t,m),x in d.groupby(['study','trait','mode']):
 r.append([study,t,m,len(x),mean_absolute_error(x.outcome,x.prediction),spearmanr(x.outcome,x.prediction).statistic])
r=pd.DataFrame(r,columns=['study','trait','mode','n','MAE_log2','rho']);r.to_csv('nested_summary.csv',index=False);print(r.round(4).to_string(index=False))
