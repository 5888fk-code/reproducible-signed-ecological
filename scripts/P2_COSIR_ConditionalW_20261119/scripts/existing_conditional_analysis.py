from pathlib import Path
import json,numpy as np,pandas as pd,itertools
from scipy.spatial import cKDTree
from scipy.linalg import helmert
from conditional_model import fit_predict_gene_residuals,spearman_matrix,similarity
OUT=Path(__file__).resolve().parents[1];P=['VASCULAR','HYPOXIA','IMMUNE','ECM','NEURAL','REACTIVE'];A=pd.read_csv(OUT/'inputs/frozen_projected_d8.tsv',sep='\t',index_col=0).loc[:,P].to_numpy();W=pd.read_csv(OUT/'inputs/W_frozen_reference.tsv',sep='\t',index_col=0).loc[P,P].to_numpy();manifest=pd.read_csv(OUT/'inputs/existing_validation_manifest.tsv',sep='\t');rng=np.random.default_rng(20261119);data=[];inclusions=[];types=None
for r in manifest.itertuples():
 key=r.cohort+'__'+r.section;archive=np.load(OUT/'processed'/(key+'.npz'));d={k:archive[k] for k in archive.files if k!='barcode'};mask=np.isfinite(d['fractions']).all(axis=1)&np.isfinite(d['fractions_ridge']).all(axis=1)&np.isfinite(d['fractions_close']).all(axis=1);assert mask.sum()>=100;types=d['types'];inclusions.append(dict(cohort=r.cohort,patient=r.patient,section=r.section,total_spots=len(mask),estimable_spots=int(mask.sum()),zero_marker_spots_excluded=int((~mask).sum()),reference_patient_role='D01 twelve donors; cross-study overlap unresolved',source_validation_role='Original spatial validation, retrospective conditional extension'))
 data.append(dict(patient=r.cohort+'__'+str(r.patient),cohort=r.cohort,section=r.section,R=d['gene_residual'][mask],S=d['scores'][mask],fractions=d['fractions'][mask],fractions_ridge=d['fractions_ridge'][mask],fractions_close=d['fractions_close'][mask],depth=np.column_stack([np.log1p(d['gene_library'][mask]),np.log1p(d['detected_genes'][mask])]),F0=d['F0'][mask],xy=d['xy'][mask]))
pd.DataFrame(inclusions).to_csv(OUT/'results/existing_spot_inclusion.tsv',sep='\t',index=False);patients=sorted({d['patient'] for d in data});models=['raw','depth','composition_depth','composition_quadratic_depth','ridge_mixture_depth','closeexcluded_mixture_depth','composition_depth_F0'];all_matrices={};prediction_rows=[];effects=[]
for d in data:
 comp=lambda f:np.log(f+.01)@helmert(len(types),full=False).T
 c=comp(d['fractions']);rc=comp(d['fractions_ridge']);cc=comp(d['fractions_close']);quadratic=np.column_stack([c[:,i]*c[:,j] for i in range(c.shape[1]) for j in range(i,c.shape[1])]);d['features']=dict(depth=d['depth'],composition_depth=np.column_stack([d['depth'],c]),composition_quadratic_depth=np.column_stack([d['depth'],c,quadratic]),ridge_mixture_depth=np.column_stack([d['depth'],rc]),closeexcluded_mixture_depth=np.column_stack([d['depth'],cc]),composition_depth_F0=np.column_stack([d['depth'],c,d['F0']]))
def pool(sections):
 return dict(patient=sections[0]['patient'],cohort=sections[0]['cohort'],R=np.vstack([x['R'] for x in sections]),S=np.vstack([x['S'] for x in sections]),features={m:np.vstack([x['features'][m] for x in sections]) for m in models[1:]},sections=sections)
for d in data:
 d['features']['composition_depth_OLS']=d['features']['composition_depth'];d['features']['composition_quadratic_depth_OLS']=d['features']['composition_quadratic_depth']
models+=['composition_depth_OLS','composition_quadratic_depth_OLS']
pooled={p:pool([d for d in data if d['patient']==p]) for p in patients};saved={};coef=[]
for p,test in pooled.items():
 train=[d for pp,d in pooled.items() if pp!=p];residuals={'raw':test['R']}
 for m in models[1:]:
  R,c=fit_predict_gene_residuals(train,test,m,penalty=0. if m.endswith('_OLS') else 1.);residuals[m]=R;coef.append(dict(patient=p,model=m,coefficients=c))
 for m,R in residuals.items():
  scores=R@A;M=spearman_matrix(scores);all_matrices[(p,m)]=M
  for j in range(6):
   centered=scores[:,j]-scores[:,j].mean();original=test['S'][:,j]-test['S'][:,j].mean();prediction_rows.append(dict(patient=p,cohort=test['cohort'],model=m,program=P[j],heldout_centered_variance_reduction=float(1-centered@centered/(original@original)),heldout_R2=float(1-np.sum(scores[:,j]**2)/np.sum(test['S'][:,j]**2)),interpretation='Prediction variance reduction relative to original score, not causal attribution or proof of exact cell fractions'))
  for j,k in itertools.combinations(range(6),2):effects.append(dict(patient=p,cohort=test['cohort'],model=m,program_1=P[j],program_2=P[k],coupling=M[j,k],frozen_W=W[j,k]))
 saved[p]=residuals;np.savez_compressed(OUT/'processed'/(p+'_original_cohort_conditional.npz'),**residuals)
 # Geometric block sensitivity, not invented histopathology.
 for tilewidth in [4,8]:
  parts=[];start=0
  for section in test['sections']:
   end=start+len(section['R']);S=residuals['composition_depth'][start:end]@A;xy=section['xy'];spacing=np.median(cKDTree(xy).query(xy,k=2)[0][:,1]);tiles=np.floor((xy-xy.min(axis=0))/(spacing*tilewidth)).astype(int);labels=pd.factorize(pd.MultiIndex.from_arrays([tiles[:,0],tiles[:,1]]))[0];size=np.bincount(labels);means=np.zeros((len(size),6));np.add.at(means,labels,S);means/=size[:,None];parts.append(S-means[labels]);start=end
  model='composition_depth_geometricblocks'+str(tilewidth);M=spearman_matrix(np.vstack(parts));all_matrices[(p,model)]=M
  for j,k in itertools.combinations(range(6),2):effects.append(dict(patient=p,cohort=test['cohort'],model=model,program_1=P[j],program_2=P[k],coupling=M[j,k],frozen_W=W[j,k]))
 print('CONDITIONAL ORIGINAL PATIENT',p,'complete',flush=True)
(OUT/'manifests/conditional_cohort_coefficients.json').write_text(json.dumps(coef));pd.DataFrame(prediction_rows).to_csv(OUT/'results/heldout_score_prediction.tsv',sep='\t',index=False);pd.DataFrame(effects).to_csv(OUT/'results/original_cohort_15_edges_by_patient.tsv',sep='\t',index=False)
summary=[];edge_summaries=[];perms=list(itertools.permutations(range(6)));primary_models=models+['composition_depth_geometricblocks4','composition_depth_geometricblocks8']
def summarize(name,patient_ids,model,mats):
 mats=np.asarray(mats);cons=np.median(mats,axis=0);obs=similarity(cons,W);bix=rng.integers(0,len(mats),size=(3000,len(mats)));boot=np.array([similarity(np.median(mats[ix],axis=0),W) for ix in bix]);null=np.array([similarity(cons,W[np.ix_(q,q)]) for q in perms]);lo,hi=np.quantile(boot,[.025,.975]);summary.append(dict(cohort=name,model=model,patients=len(mats),similarity=obs,CI95_low=lo,CI95_high=hi,label_specificity_p=float((null>=obs-1e-12).mean()),sign_agreement_edges=int((np.sign(cons[np.triu_indices(6,1)])==np.sign(W[np.triu_indices(6,1)])).sum()),null='All720 joint labels; measured fields and autocorrelation unchanged; matched directions separately'))
 pd.DataFrame(cons,index=P,columns=P).to_csv(OUT/'results'/('W_'+name+'_'+model+'.tsv'),sep='\t');np.save(OUT/'results'/('matrices_'+name+'_'+model+'.npy'),mats);np.save(OUT/'results'/('bootstrap_'+name+'_'+model+'.npy'),boot);np.save(OUT/'results'/('label_null_'+name+'_'+model+'.npy'),null)
 for j,k in itertools.combinations(range(6),2):
  vals=np.median(mats[bix,j,k],axis=1);l,h=np.quantile(vals,[.025,.975]);signed=mats[:,j,k]*np.sign(W[j,k]);sg=np.array(list(itertools.product([-1,1],repeat=len(signed))));pval=float(((sg@signed)>=signed.sum()-1e-12).mean());edge_summaries.append(dict(cohort=name,model=model,program_1=P[j],program_2=P[k],frozen_W=W[j,k],conditional_coupling=cons[j,k],CI95_low=l,CI95_high=h,agree_patients=int((signed>0).sum()),patients=len(mats),directional_patient_signflip_p=pval))
for cohort in ['A','B','pooled_retrospective']:
 ids=[p for p in patients if cohort=='pooled_retrospective' or pooled[p]['cohort']==cohort]
 for model in primary_models:summarize(cohort,ids,model,[all_matrices[(p,model)] for p in ids])
# Reciprocal whole-cohort nuisance-model transfer uses no target-cohort score fit.
for cohort in ['A','B']:
 testids=[p for p in patients if pooled[p]['cohort']==cohort];train=[d for p,d in pooled.items() if d['cohort']!=cohort];matrices=[]
 for p in testids:
  R,_=fit_predict_gene_residuals(train,pooled[p],'composition_depth');matrices.append(spearman_matrix(R@A))
 summarize(cohort,testids,'opposite_cohort_trained_composition_depth',matrices)
summary=pd.DataFrame(summary);summary.to_csv(OUT/'results/original_cohort_network_results.tsv',sep='\t',index=False);edges=pd.DataFrame(edge_summaries)
def bh(v):
 a=v.to_numpy();ix=np.argsort(a);out=np.empty(len(a));out[ix]=np.minimum(1,np.minimum.accumulate((a[ix]*15/np.arange(1,len(a)+1))[::-1])[::-1]);return out
edges['q_BH_15_secondary']=edges.groupby(['cohort','model']).directional_patient_signflip_p.transform(bh);edges.to_csv(OUT/'results/original_cohort_15_edges_complete.tsv',sep='\t',index=False)
(OUT/'manifests/existing_conditional_primary_complete.json').write_text(json.dumps(dict(status='COMPLETE',cohorts=2,patients=len(pooled),sections=len(data),spots=sum(len(d['R']) for d in data),primary_model='composition_depth',nuisance_training='patient-held-out; reciprocal cohort sensitivity',niche_covariate='Independent true pathology unavailable; geometric blocks explicitly separate',matched_null_pending=True),indent=2))
print(summary[summary.model.isin(['raw','composition_depth','composition_quadratic_depth','opposite_cohort_trained_composition_depth'])].to_string(index=False),flush=True)
