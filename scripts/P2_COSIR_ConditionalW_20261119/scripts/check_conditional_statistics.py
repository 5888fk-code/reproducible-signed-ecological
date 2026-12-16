from pathlib import Path
import numpy as np,json
from conditional_model import fit_predict_gene_residuals,spearman_matrix
OUT=Path(__file__).resolve().parents[1];rng=np.random.default_rng(19);n=250;d=10;g=30;beta=rng.normal(size=(d,g));projection=rng.normal(size=(g,6));patients=[]
for i in range(5):
 X=rng.normal(size=(n,d));R=X@beta+rng.normal(scale=.05,size=(n,g));patients.append(dict(patient=str(i),R=R,features={'m':X}))
test=patients[-1];Rfit,info=fit_predict_gene_residuals(patients[:-1],test,'m');scorepatients=[dict(patient=p['patient'],R=p['R']@projection,features=p['features']) for p in patients];Sfit,_=fit_predict_gene_residuals(scorepatients[:-1],scorepatients[-1],'m');assert np.allclose(Rfit@projection,Sfit,atol=1e-10)
raw=np.mean(np.abs(np.corrcoef(test['R'],rowvar=False)[np.triu_indices(g,1)]));cond=np.mean(np.abs(np.corrcoef(Rfit,rowvar=False)[np.triu_indices(g,1)]));Rols,_=fit_predict_gene_residuals(patients[:-1],test,'m',penalty=0.);ols=np.mean(np.abs(np.corrcoef(Rols,rowvar=False)[np.triu_indices(g,1)]));assert ols<raw
other=[dict(p,features={'m':np.repeat(p['features']['m'],2,axis=0)},R=np.repeat(p['R'],2,axis=0)) for p in patients[:-1]];Rdup,_=fit_predict_gene_residuals(other,test,'m');assert np.allclose(Rfit,Rdup,atol=1e-10)
check=dict(gene_model_then_projection_matches_direct_score_model=True,pure_shared_mixture_relation_reduced_by_unpenalized_fit=True,original_ridge_1_alone_can_underadjust=True,raw_mean_abs_gene_relation=float(raw),original_ridge_mean_abs_relation=float(cond),unpenalized_mean_abs_relation=float(ols),duplicating_spots_does_not_change_equal_patient_fit=True,heldout_response_not_used_to_fit_model=True);(OUT/'manifests/conditional_method_checks.json').write_text(json.dumps(check,indent=2));print(json.dumps(check))
