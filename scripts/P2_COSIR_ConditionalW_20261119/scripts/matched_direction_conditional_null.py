"""Archived gene-feature-matched directions evaluated on unchanged spatial data.

The 201-dimensional gene fields, coordinates and mixture estimates are intact;
direction randomization asks whether biological W alignment exceeds the frozen
matched direction reference. It is not a claim of causal independence.
"""
from pathlib import Path
import json,numpy as np,pandas as pd
from scipy.stats import rankdata
OUT=Path(__file__).resolve().parents[1];P=['VASCULAR','HYPOXIA','IMMUNE','ECM','NEURAL','REACTIVE'];B=1000;genes=pd.read_csv(OUT/'inputs/matched_null_direction_genes.tsv',sep='\t').gene.tolist();columns=pd.read_csv(OUT/'inputs/matched_null_direction_columns.tsv',sep='\t');D=np.fromfile(OUT/'inputs/matched_null_directions_f64.bin',dtype='<f8').reshape((len(columns),len(genes))).T;lookup=dict(zip(columns.name,columns.column));order=[lookup[p+'__'+str(b)] for b in range(1,B+1) for p in P];D=D[:,order];W=pd.read_csv(OUT/'inputs/W_frozen_reference.tsv',sep='\t',index_col=0).loc[P,P].to_numpy();tri=np.triu_indices(6,1);wrank=rankdata(W[tri]);wrank-=wrank.mean();wnorm=np.linalg.norm(wrank);manifest=pd.read_csv(OUT/'inputs/existing_validation_manifest.tsv',sep='\t');patients=sorted(set(manifest.cohort+'__'+manifest.patient.astype(str)));results=[]
for patient in patients:
 p=OUT/'processed'/(patient+'_original_cohort_conditional.npz')
 if not p.exists():raise RuntimeError('Original conditional residual not ready')
 r=np.load(p);save=OUT/'processed'/(patient+'_matched_direction_null.npz')
 arrays=dict(np.load(save)) if save.exists() else {}
 for model in ['raw','composition_depth','composition_depth_OLS','composition_quadratic_depth_OLS']:
  if model in arrays:continue
  residual=r[model];mats=[]
  for start in range(0,B,50):
   end=min(B,start+50);scores=residual@D[:,start*6:end*6];rank=rankdata(scores,axis=0);rank-=rank.mean(axis=0);norm=np.linalg.norm(rank,axis=0);rank=np.divide(rank,norm,out=np.zeros_like(rank),where=norm>0);rank=rank.reshape((len(rank),end-start,6));mats.append(np.einsum('nbi,nbj->bij',rank,rank,optimize=True))
  arrays[model]=np.concatenate(mats)
 np.savez_compressed(save,**arrays);print('MATCHED_SPATIAL_DIRECTION_NULL',patient,'all1000 complete',flush=True)
primary=pd.read_csv(OUT/'results/original_cohort_network_results.tsv',sep='\t')
for cohort in ['A','B','pooled_retrospective']:
 ids=[p for p in patients if cohort=='pooled_retrospective' or p.startswith(cohort+'__')]
 for model in ['raw','composition_depth','composition_depth_OLS','composition_quadratic_depth_OLS']:
  cons=np.median(np.array([np.load(OUT/'processed'/(p+'_matched_direction_null.npz'))[model] for p in ids]),axis=0);vals=cons[:,tri[0],tri[1]];ranks=rankdata(vals,axis=1);ranks-=ranks.mean(axis=1)[:,None];sims=(ranks@wrank)/(np.linalg.norm(ranks,axis=1)*wnorm);obs=primary[(primary.cohort==cohort)&(primary.model==model)].similarity.iloc[0];p=(1+np.sum(sims>=obs-1e-12))/(B+1);results.append(dict(cohort=cohort,model=model,observed_similarity=obs,matched_direction_null_n=B,null_median=float(np.median(sims)),null_q95=float(np.quantile(sims,.95)),null_q99=float(np.quantile(sims,.99)),empirical_p=float(p),null_scope='Original frozen gene-statistics matched random direction identity, same201-gene fields and same mixture/nuisance model; no coordinate shuffling',inference_role='Retrospective annotation specificity control; not intervention or true cell proportion guarantee'));np.save(OUT/'results'/('matched_direction_null_'+cohort+'_'+model+'.npy'),sims)
pd.DataFrame(results).to_csv(OUT/'results/matched_direction_network_results.tsv',sep='\t',index=False);(OUT/'manifests/matched_direction_conditional_null_complete.json').write_text(json.dumps(dict(status='COMPLETE',draws=1000,patients=len(patients),matching='Exactly regenerated original frozen matched gene-pool draws',positions_and201_gene_fields_unchanged=True),indent=2));print(pd.DataFrame(results).to_string(index=False),flush=True)
