from pathlib import Path
import numpy as np,pandas as pd,json
from scipy.stats import rankdata
from conditional_model import spearman_matrix,similarity
OUT=Path(__file__).resolve().parents[1];manifest=pd.read_csv(OUT/'inputs/existing_validation_manifest.tsv',sep='\t');P=['VASCULAR','HYPOXIA','IMMUNE','ECM','NEURAL','REACTIVE'];W=pd.read_csv(OUT/'inputs/W_frozen_reference.tsv',sep='\t',index_col=0).loc[P,P].to_numpy();R=[];sections={}
for r in manifest.itertuples():sections.setdefault(r.cohort+'__'+str(r.patient),[]).append(r)
historical=[];coupling=[]
for patient,rows in sections.items():
 allscores=[];fraction=[];masks=[]
 for r in rows:
  d=np.load(OUT/'processed'/(r.cohort+'__'+r.section+'.npz'));allscores.append(d['scores']);mask=np.isfinite(d['fractions']).all(axis=1)&np.isfinite(d['fractions_ridge']).all(axis=1)&np.isfinite(d['fractions_close']).all(axis=1);fraction.append(d['fractions'][mask]);masks.append(mask)
 M=spearman_matrix(np.vstack(allscores));historical.append(dict(patient=patient,cohort=rows[0].cohort,matrix=M))
 conditional=np.load(OUT/'processed'/(patient+'_original_cohort_conditional.npz'));fractions=np.vstack(fraction);fr=rankdata(fractions,axis=0);fr-=fr.mean(axis=0);fn=np.linalg.norm(fr,axis=0);A=pd.read_csv(OUT/'inputs/frozen_projected_d8.tsv',sep='\t',index_col=0).loc[:,P].to_numpy()
 for model in ['raw','composition_depth','composition_depth_OLS','composition_quadratic_depth_OLS']:
  scores=conditional[model]@A;sr=rankdata(scores,axis=0);sr-=sr.mean(axis=0);den=np.linalg.norm(sr,axis=0)[:,None]*fn[None,:];c=np.divide(sr.T@fr,den,out=np.zeros((6,9)),where=den>0)
  for j,p in enumerate(P):coupling.append(dict(patient=patient,cohort=rows[0].cohort,model=model,program=p,mean_abs_remaining_fraction_correlation=float(np.mean(np.abs(c[j]))),max_abs_remaining_fraction_correlation=float(np.max(np.abs(c[j]))),caution='Cross-fitted partial relationship can remain; no guarantee of true composition independence'))
for cohort in ['A','B']:
 cons=np.median([x['matrix'] for x in historical if x['cohort']==cohort],axis=0);R.append(dict(cohort=cohort,all_original_eligible_spot_consensus_similarity=similarity(cons,W),same_spots_as_historical=True));pd.DataFrame(cons,index=P,columns=P).to_csv(OUT/'results'/('historical_full_spot_W_'+cohort+'.tsv'),sep='\t')
pd.DataFrame(R).to_csv(OUT/'results/historical_full_spot_reproduction.tsv',sep='\t',index=False);pd.DataFrame(coupling).to_csv(OUT/'results/remaining_mixture_association.tsv',sep='\t',index=False);print(pd.DataFrame(R).to_string(index=False));print(pd.DataFrame(coupling).groupby(['cohort','model']).mean_abs_remaining_fraction_correlation.median().to_string())
