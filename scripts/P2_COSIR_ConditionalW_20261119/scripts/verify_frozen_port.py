from pathlib import Path
import numpy as np,pandas as pd,json,hashlib
from frozen_score import score
OUT=Path(__file__).resolve().parents[1]
x=pd.read_csv(OUT/'inputs/archived_validation_input.tsv',sep='\t',index_col=0);f=pd.read_csv(OUT/'inputs/F0_frozen_loadings.tsv',sep='\t').set_index('gene').F0_loading;A=pd.read_csv(OUT/'inputs/frozen_projected_d8.tsv',sep='\t',index_col=0);genes=A.index.tolist();scores,F,R,z=score(x.loc[genes].to_numpy().T,f.loc[genes].to_numpy(),A.to_numpy());expected=pd.read_csv(OUT/'inputs/archived_validation_scores_d8.tsv',sep='\t',index_col=0);rf=pd.read_csv(OUT/'inputs/archived_validation_F0.tsv',sep='\t').F0.to_numpy();rr=pd.read_csv(OUT/'inputs/archived_validation_residual.tsv',sep='\t',index_col=0).loc[genes]
result=dict(archived_section='GSE194329 first archived section',input_scale='Original archive uses raw count matrix -> per-gene within-section z; no new logCPM transformation introduced',scores_max_abs_error=float(np.abs(scores-expected.loc[x.columns,A.columns].to_numpy()).max()),F0_max_abs_error=float(np.abs(F-rf).max()),residual_max_abs_error=float(np.abs(R-rr.loc[:,x.columns].to_numpy().T).max()),gene_n=len(genes),spots=len(scores),frozen_projection_refit=False)
assert max(result[k] for k in ['scores_max_abs_error','F0_max_abs_error','residual_max_abs_error'])<1e-10
result['status']='PASS_EXACT_ARCHIVED_SPATIAL_SCORE_REPRODUCTION';(OUT/'manifests/frozen_score_port_verification.json').write_text(json.dumps(result,indent=2));print(json.dumps(result),flush=True)
