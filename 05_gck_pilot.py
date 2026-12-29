import urllib.request,xml.etree.ElementTree as E,io,re
import numpy as np,pandas as pd
from scipy.stats import spearmanr,fisher_exact
from pathlib import Path
from sklearn.metrics import roc_auc_score
R=Path(__file__).resolve().parent
urls={'activity.csv':'https://api.mavedb.org/api/v1/score-sets/urn:mavedb:00000096-a-1/scores','abundance.csv':'https://api.mavedb.org/api/v1/score-sets/urn:mavedb:00000096-b-1/scores','validation.xml':'https://pmc-oa-opendata.s3.amazonaws.com/PMC12785307.1/PMC12785307.1.xml','prior.xlsx':'https://pmc-oa-opendata.s3.amazonaws.com/PMC10131484.1/13059_2023_2935_MOESM2_ESM.xlsx'}
import concurrent.futures
def fetch(kv):
 name,u=kv;p=R/name
 if not p.exists():p.write_bytes(urllib.request.urlopen(u,timeout=40).read())
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(fetch,urls.items()))
root=E.parse(R/'validation.xml').getroot();tab=root.find('.//table-wrap[@id="ijms-27-00156-t001"]');rows=[];lab=None;wt={};
def val(s):
 s=s.strip();m=re.match(r'([\d.]+)',s);return float(m[1]) if m else np.nan
for tr in tab.findall('.//tr')[1:]:
 a=[''.join(x.itertext()).strip() for x in tr]
 if len(a)==1:lab='Oxford' if 'Oxford' in a[0] else 'Stanford';continue
 if len(a)!=15:continue
 v=a[0];row=dict(variant=v,lab=lab,yield_mg=val(a[1]),glucose=val(a[2]),atp=val(a[3]),hill=val(a[4]),kcatA=val(a[5]),kcatB=val(a[6]),eff=val(a[7]),gsis=a[8],RAI=val(a[9]),TA50=val(a[10]),RSI=val(a[11]),EC50=val(a[12]),GKRP=a[13],evidence=a[14])
 if v=='WT':wt[lab]=row
 elif re.fullmatch('[A-Z][0-9]+[A-Z]',v):rows.append(row)
D=pd.DataFrame(rows);print('external',len(D));
for key in ['glucose','atp','kcatA','kcatB','eff','yield_mg']:D[key+'_rel']=[row[key]/wt[row.lab][key] for _,row in D.iterrows()]
D['TA50_delta']=[row.TA50-wt[row.lab]['TA50'] for _,row in D.iterrows()]
# standard HGVS three-letter to one-letter
AA=dict(zip(['Ala','Arg','Asn','Asp','Cys','Gln','Glu','Gly','His','Ile','Leu','Lys','Met','Phe','Pro','Ser','Thr','Trp','Tyr','Val'],'ARNDCQEGHILKMFPSTWYV'))
def short(x):
 x=re.fullmatch(r'p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})',str(x));return AA.get(x[1],'?')+x[2]+AA.get(x[3],'?') if x else None
for n in ['activity','abundance']:
 a=pd.read_csv(R/(n+'.csv'));a['variant']=a.hgvs_pro.map(short);a=a[a.variant.notna()].groupby('variant')[['score','se']].mean().rename(columns={'score':n,'se':n+'_se'});D=D.merge(a,on='variant',how='left')
old=pd.read_excel(R/'prior.xlsx',sheet_name='kinetics');known=set(old.variant.map(short));opath=pd.read_excel(R/'prior.xlsx',sheet_name='pathogenicity');oldknown=set(opath.mutation);D['prior_kinetics_overlap']=D.variant.isin(known);D['prior_pathogenicity_overlap']=D.variant.isin(oldknown)
D['defect']=D.evidence.str.startswith('PS3');D['activity_flag']=D.activity<.66;D['abundance_flag']=D.abundance<.58;D['either_flag']=D.activity_flag|D.abundance_flag
D.to_csv(R/'external_variant_join.csv',index=False);print(D[['variant','lab','RAI','RSI','glucose_rel','kcatA_rel','activity','abundance','evidence','prior_kinetics_overlap','prior_pathogenicity_overlap']].to_string(index=False))
out=[]
for group,X in [('all',D),('no_prior_kinetic_variant',D[~D.prior_kinetics_overlap]),('no_prior_kinetic_or_pathogenicity_variant',D[~(D.prior_kinetics_overlap|D.prior_pathogenicity_overlap)])]:
 X=X.dropna(subset=['activity','abundance']);print(group,len(X));
 for k in ['activity_flag','abundance_flag','either_flag']:
  tp=((X.defect)&(X[k])).sum();fp=((~X.defect)&(X[k])).sum();fn=((X.defect)&(~X[k])).sum();tn=((~X.defect)&(~X[k])).sum();out.append(dict(group=group,method=k,tp=tp,fp=fp,fn=fn,tn=tn));print(k,tp,fp,fn,tn)
 for p in ['RAI','RSI','TA50_delta','glucose_rel','kcatA_rel','atp_rel','eff_rel']:
  for k in ['activity','abundance']:
   z=X[[p,k]].dropna();h=spearmanr(z[p],z[k]);print('CORR',p,k,len(z),h.statistic,h.pvalue)
 print('stability-only',X[(X.RAI>=.5)&(X.RSI<.58)][['variant','RAI','RSI','activity','abundance','activity_flag','either_flag']].to_string(index=False))
pd.DataFrame(out).to_csv(R/'classification_summary.csv',index=False)
