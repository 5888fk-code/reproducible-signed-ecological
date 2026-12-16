"""Independently reconstruct the main covariance outputs from shared small data.

Run from Supplementary_Data_4 or the task root. No original expression download
or manuscript environment is required beyond numpy and pandas.
"""
from pathlib import Path
import numpy as np,pandas as pd,json
ROOT=Path(__file__).resolve().parents[1];d=pd.read_csv(ROOT/'inputs/regional_lineage_expression_mass.tsv',sep='\t');P=['VASCULAR','HYPOXIA','IMMUNE','ECM','NEURAL','REACTIVE'];lineages=sorted(d.lineage.unique());sites=d[['patient','site']].drop_duplicates().sort_values(['patient','site']);n=[];mass=[];donors=[]
for r in sites.itertuples():
 s=d[(d.patient==r.patient)&(d.site==r.site)];n.append(s.drop_duplicates('lineage').set_index('lineage').loc[lineages,'captured_nuclei'].to_numpy());mass.append(s.pivot(index='lineage',columns='program',values='normalized_expression_mass').loc[lineages,P].to_numpy());donors.append(r.patient)
n=np.array(n);mass=np.array(mass);donors=np.array(donors);proportions=n/n.sum(axis=1)[:,None];y=mass.sum(axis=1)/n.sum(axis=1)[:,None];pn=[];pm=[];py=[];regional=[]
for p in sorted(set(donors)):
 ix=np.flatnonzero(donors==p);count=n[ix].sum(axis=0);mu=mass[ix].sum(axis=0)/count[:,None];pn.append(count/count.sum());pm.append(mu);py.append(mass[ix].sum(axis=(0,1))/count.sum());ref=proportions[ix].mean(axis=0);c=(proportions[ix]-ref)@mu;s=y[ix]-proportions[ix]@mu
 cov=lambda x,z:(x-x.mean(axis=0)).T@(z-z.mean(axis=0))/(len(x)-1)
 total=cov(y[ix],y[ix]);sd=np.sqrt(np.diag(total));den=sd[:,None]*sd[None,:];terms=dict(total=total,composition=cov(c,c),within_lineage=cov(s,s),cross=cov(c,s)+cov(s,c));regional.append({k:v/den for k,v in terms.items()})
pn=np.array(pn);pm=np.array(pm);py=np.array(py);p0=pn.mean(axis=0);mu0=pm.mean(axis=0);interaction=np.sum((pn-p0)[:,:,None]*(pm-mu0),axis=1);c=np.sum((pn-p0)[:,:,None]*mu0,axis=1)+interaction/2;s=np.sum(p0[None,:,None]*(pm-mu0),axis=1)+interaction/2
terms=dict(total=cov(py,py),composition=cov(c,c),within_lineage=cov(s,s),cross=cov(c,s)+cov(s,c));checks=[]
for key,m in terms.items():
 expected=pd.read_csv(ROOT/'results'/('patient_covariance_'+key+'.tsv'),sep='\t',index_col=0).loc[P,P].to_numpy();error=np.max(np.abs(m-expected));assert error<1e-10;checks.append(dict(result='patient_'+key,max_absolute_error=float(error)))
 expected=pd.read_csv(ROOT/'results'/('regional_standardized_covariance_'+key+'.tsv'),sep='\t',index_col=0).loc[P,P].to_numpy();m=np.mean([r[key] for r in regional],axis=0);error=np.max(np.abs(m-expected));assert error<1e-10;checks.append(dict(result='regional_'+key,max_absolute_error=float(error)))
(ROOT/'manifests/shared_data_reproduction_checks.json').write_text(json.dumps(checks,indent=2));print('All eight covariance matrices independently reproduced from the shared small table.')
