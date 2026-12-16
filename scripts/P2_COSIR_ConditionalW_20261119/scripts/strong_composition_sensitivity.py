from pathlib import Path
import json,numpy as np,pandas as pd,itertools
from scipy.sparse import csc_matrix
from scipy.linalg import helmert
from composition_reference import CompositionReference
from conditional_model import fit_predict_gene_residuals,spearman_matrix,similarity
OUT=Path(__file__).resolve().parents[1];ROOT=OUT.parent;rng=np.random.default_rng(20261119);manifest=pd.read_csv(OUT/'inputs/existing_validation_manifest.tsv',sep='\t');P=['VASCULAR','HYPOXIA','IMMUNE','ECM','NEURAL','REACTIVE'];A=pd.read_csv(OUT/'inputs/frozen_projected_d8.tsv',sep='\t',index_col=0).loc[:,P].to_numpy();W=pd.read_csv(OUT/'inputs/W_frozen_reference.tsv',sep='\t',index_col=0).loc[P,P].to_numpy();ref=CompositionReference(ROOT,annotation='coarse');sections=[];bench=[];markerlogs=[]
for r in manifest.itertuples():
 key=r.cohort+'__'+r.section;dest=OUT/'processed'/(key+'_coarse_mixture.npz');d=np.load(OUT/'processed'/(key+'.npz'))
 if dest.exists():fractions=np.load(dest)['fractions']
 else:
  prefix=OUT/r.prefix;gn=pd.read_csv(str(prefix)+'_genes.tsv',sep='\t').gene.to_numpy();mult=pd.Series(gn).value_counts();available=set(mult[mult==1].index);lookup={g:i for i,g in enumerate(gn)};data=np.fromfile(str(prefix)+'_data.f64',dtype='<f8');ind=np.fromfile(str(prefix)+'_indices.i32',dtype='<i4');ptr=np.fromfile(str(prefix)+'_indptr.i32',dtype='<i4');counts=csc_matrix((data,ind,ptr),shape=(r.gene_n,r.spot_n)).T.tocsr();markers=ref.select(available);fractions,fit=ref.infer(counts,lookup,markers);np.savez_compressed(dest,fractions=fractions,types=np.array(ref.types));pd.DataFrame(dict(gene=ref.genes[markers])).to_csv(OUT/'inputs'/(key+'_18state_markers.tsv'),sep='\t',index=False);markerlogs.append(dict(section=key,**fit));print('18STATE_MIXTURE_READY',key,flush=True)
 mask=np.isfinite(d['fractions']).all(axis=1)&np.isfinite(d['fractions_ridge']).all(axis=1)&np.isfinite(d['fractions_close']).all(axis=1)&np.isfinite(fractions).all(axis=1);depth=np.column_stack([np.log1p(d['gene_library'][mask]),np.log1p(d['detected_genes'][mask])]);c=np.log(d['fractions'][mask]+.01)@helmert(9,full=False).T;coarse=np.log(fractions[mask]+.01)@helmert(18,full=False).T;quad=np.column_stack([c[:,i]*c[:,j] for i in range(8) for j in range(i,8)]);sections.append(dict(patient=r.cohort+'__'+str(r.patient),cohort=r.cohort,R=d['gene_residual'][mask],features=dict(composition_depth_OLS=np.column_stack([depth,c]),composition_quadratic_depth_OLS=np.column_stack([depth,c,quad]),state18_depth_OLS=np.column_stack([depth,coarse]))))
pd.DataFrame(markerlogs).to_csv(OUT/'results/18state_mixture_quality.tsv',sep='\t',index=False);patients=sorted({x['patient'] for x in sections});pooled={p:dict(patient=p,cohort=[d['cohort'] for d in sections if d['patient']==p][0],R=np.vstack([d['R'] for d in sections if d['patient']==p]),features={m:np.vstack([d['features'][m] for d in sections if d['patient']==p]) for m in sections[0]['features']}) for p in patients};mats={};records=[]
for p,test in pooled.items():
 train=[d for pp,d in pooled.items() if pp!=p];state,_=fit_predict_gene_residuals(train,test,'state18_depth_OLS',penalty=0.);mats[(p,'state18_depth_OLS')]=spearman_matrix(state@A)
 for model in ['composition_depth_OLS','composition_quadratic_depth_OLS','state18_depth_OLS']:
  X=test['features'][model];mu=X.mean(axis=0);sd=X.std(axis=0);Z=np.column_stack([np.ones(len(X)),(X-mu)/np.where(sd>1e-12,sd,1)]);coef=np.linalg.lstsq(Z,test['R'],rcond=1e-10)[0];R=test['R']-Z@coef;name='withinpatient_'+model;mats[(p,name)]=spearman_matrix(R@A);np.savez_compressed(OUT/'processed'/(p+'_'+name+'.npz'),residual=R);maxorth=float(np.abs(Z.T@R).max());records.append(dict(patient=p,model=name,spot_n=len(R),design_rank=int(np.linalg.matrix_rank(Z)),max_design_residual_dot_product=maxorth,interpretation='Within-patient descriptive overcontrol sensitivity; not an out-of-patient prediction claim'))
 # Reciprocal OLS nuisance transfer.
 train=[d for pp,d in pooled.items() if d['cohort']!=test['cohort']];R,_=fit_predict_gene_residuals(train,test,'composition_depth_OLS',penalty=0.);mats[(p,'opposite_cohort_trained_composition_depth_OLS')]=spearman_matrix(R@A)
pd.DataFrame(records).to_csv(OUT/'results/within_patient_composition_orthogonality.tsv',sep='\t',index=False)
summary=[];edges=[];perms=list(itertools.permutations(range(6)))
for cohort in ['A','B','pooled_retrospective']:
 ids=[p for p in patients if cohort=='pooled_retrospective' or pooled[p]['cohort']==cohort]
 for model in sorted({m for p,m in mats}):
  matrices=np.asarray([mats[(p,model)] for p in ids]);M=np.median(matrices,axis=0);obs=similarity(M,W);boot=np.array([similarity(np.median(matrices[ix],axis=0),W) for ix in rng.integers(0,len(ids),size=(3000,len(ids)))]);lo,hi=np.quantile(boot,[.025,.975]);null=np.array([similarity(M,W[np.ix_(perm,perm)]) for perm in perms]);summary.append(dict(cohort=cohort,model=model,patients=len(ids),similarity=obs,CI95_low=lo,CI95_high=hi,label_specificity_p=float((null>=obs-1e-12).mean()),timing='Required stronger composition sensitivity after primary models; not chosen by P'));pd.DataFrame(M,index=P,columns=P).to_csv(OUT/'results'/('W_'+cohort+'_'+model+'.tsv'),sep='\t')
  for j,k in itertools.combinations(range(6),2):edges.append(dict(cohort=cohort,model=model,program_1=P[j],program_2=P[k],coupling=M[j,k],frozen_W=W[j,k]))
pd.DataFrame(summary).to_csv(OUT/'results/strong_composition_sensitivity_network.tsv',sep='\t',index=False);pd.DataFrame(edges).to_csv(OUT/'results/strong_composition_sensitivity_15edges.tsv',sep='\t',index=False)
# Reference-only cross-donor mixtures have known proportions. They calibrate
# patient variability but do not guarantee transfer from nuclei to tissue spots.
for kind in ['broad','coarse']:
 rr=CompositionReference(ROOT,annotation=kind);markers=rr.select(set(rr.genes));reference=rr.sig.copy()
 for i,donor in enumerate(rr.donors):
  sig=np.nanmean(np.delete(rr.prof,i,axis=0),axis=0);present=np.isfinite(rr.prof[i]).all(axis=1);truth=rng.dirichlet(np.repeat(1.,present.sum()),size=20);full=np.zeros((20,len(rr.types)));full[:,present]=truth;Y=truth@rr.prof[i,present];G=sig[:,markers].T;weight=1/np.sqrt(G.mean(axis=1)+.1);G*=weight[:,None];from scipy.optimize import nnls
  coef=np.array([nnls(G,y[markers]*weight,maxiter=1000)[0] for y in Y]);estimate=coef/coef.sum(axis=1)[:,None];bench.append(dict(reference_level=kind,heldout_donor=donor,mean_absolute_fraction_error=float(np.abs(estimate-full).mean()),RMSE=float(np.sqrt(np.mean((estimate-full)**2))),simulated_mixtures=20,definition='Known fractions mixed from actual heldout-donor lineage means; training reference leaves that donor out; marker pool fixed on full reference, not a fully nested feature-selection benchmark',scope='reference-only calibration, not measured spatial-cell truth'))
pd.DataFrame(bench).to_csv(OUT/'results/reference_mixture_calibration.tsv',sep='\t',index=False);(OUT/'manifests/strong_composition_sensitivity_complete.json').write_text(json.dumps(dict(status='COMPLETE',patients=len(patients),coarse_types=18,models=sorted({m for p,m in mats}),no_new_biological_hypothesis=True),indent=2));print(pd.DataFrame(summary).to_string(index=False),flush=True)
