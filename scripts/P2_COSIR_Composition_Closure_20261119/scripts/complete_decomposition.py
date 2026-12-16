from pathlib import Path
import json,hashlib,itertools
import numpy as np,pandas as pd
OUT=Path(__file__).resolve().parents[1];ROOT=OUT.parent;BIO=ROOT/'P2_COSIR_Biology_Exploratory_20261119';MECH=ROOT/'P2_COSIR_Mechanism_Validation_20261119';QC=ROOT/'P2_COSIR_GateResolution_20261119'
rng=np.random.default_rng(20261119);programs=['VASCULAR','HYPOXIA','IMMUNE','ECM','NEURAL','REACTIVE'];short=['VAS','HYP','IMM','ECM','NEU','REA']
weights_path=ROOT/'Paper2_Submission_Master_20261112/Analysis/paper2/GBM_Paper2_BiologicalDirections_Trajectory_MRI/02_freeze/mechanism_direction_weights.tsv';w=pd.read_csv(weights_path,sep='\t');ontology=pd.read_csv(QC/'00_audit/D01_author_ontology_and_input_counts.tsv',sep='\t');mapper=ontology[['cell_status','annotation_coarse','primary_broad_lineage']].drop_duplicates();assert not mapper.duplicated(['cell_status','annotation_coarse']).any()
a=np.load(MECH/'results/regional_RNA_aggregates.npz');g=pd.read_csv(MECH/'results/regional_celltype_groups.tsv',sep='\t');g=g.merge(mapper,on=['cell_status','annotation_coarse'],how='left',validate='many_to_one');assert g.primary_broad_lineage.notna().all();genes=a['genes'];lookup={x:i for i,x in enumerate(genes)};n=a['group_n'];M=np.zeros((len(genes),6))
for j,p in enumerate(programs):
 sub=w[w.direction==p]
 for r in sub.itertuples():M[lookup[r.gene],j]=r.weight/sub.weight.sum()
mass=a['normalized_sum']@M
for j,p in enumerate(programs):g[p]=mass[:,j]
lineages=sorted(g.primary_broad_lineage.unique());donors=sorted(g.donor_id.unique());site=[]
for (p,s),v in g.groupby(['donor_id','site_id']):
 record=dict(patient=p,site=s,total_nuclei=int(v.nuclei_n.sum()));site.append(record)
sites=pd.DataFrame(site);N=np.zeros((len(sites),len(lineages)));X=np.zeros((len(sites),len(lineages),6))
for i,row in sites.iterrows():
 v=g[(g.donor_id==row.patient)&(g.site_id==row.site)]
 for k,lineage in enumerate(lineages):
  sub=v[v.primary_broad_lineage==lineage];N[i,k]=sub.nuclei_n.sum();X[i,k]=sub[programs].sum().to_numpy()
P=N/N.sum(axis=1)[:,None];mass_fraction=X/N.sum(axis=1)[:,None,None];Y=mass_fraction.sum(axis=1)
shared=[]
for i,site in sites.iterrows():
 for k,lineage in enumerate(lineages):
  for j,program in enumerate(programs):shared.append(dict(patient=site.patient,site=site.site,lineage=lineage,program=program,captured_nuclei=int(N[i,k]),normalized_expression_mass=float(X[i,k,j]),lineage_observed=bool(N[i,k]>0)))
pd.DataFrame(shared).to_csv(OUT/'inputs/regional_lineage_expression_mass.tsv',sep='\t',index=False)
# Patient expression is all captured nuclei pooled. All nine lineages observed
# in all patients; site-level missing types remain unobserved, never imputed.
PN=[];PM=[];PY=[]
for p in donors:
 ix=sites.index[sites.patient==p];nn=N[ix].sum(axis=0);mm=X[ix].sum(axis=0);assert (nn>0).all();PN.append(nn/nn.sum());PM.append(mm/nn[:,None]);PY.append(mm.sum(axis=0)/nn.sum())
PN=np.array(PN);PM=np.array(PM);PY=np.array(PY);p0=PN.mean(axis=0);mu0=PM.mean(axis=0);baseline=np.sum(p0[:,None]*mu0,axis=0)
Cmain=np.sum((PN-p0)[:,:,None]*mu0,axis=1);Smain=np.sum(p0[None,:,None]*(PM-mu0),axis=1);I=np.sum((PN-p0)[:,:,None]*(PM-mu0),axis=1);C=Cmain+I/2;S=Smain+I/2
assert np.allclose(PY-baseline,C+S,atol=1e-10)
rows=[]
for i,p in enumerate(donors):
 for j,program in enumerate(programs):rows.append(dict(patient=p,program=program,total_expression_CP10K=PY[i,j],common_reference_CP10K=baseline[j],composition_main=Cmain[i,j],within_lineage_main=Smain[i,j],interaction=I[i,j],symmetric_composition=C[i,j],symmetric_within_lineage=S[i,j]))
pd.DataFrame(rows).to_csv(OUT/'results/patient_symmetric_decomposition.tsv',sep='\t',index=False)
def covparts(y,c,s):
 cy=np.cov(y,rowvar=False,ddof=1);cc=np.cov(c,rowvar=False,ddof=1);ss=np.cov(s,rowvar=False,ddof=1);cross=(c-c.mean(axis=0)).T@(s-s.mean(axis=0))/(len(y)-1);cross=cross+cross.T
 assert np.allclose(cy,cc+ss+cross,atol=1e-9)
 return dict(total=cy,composition=cc,within_lineage=ss,cross=cross)
patient_parts=covparts(PY,C,S);boot=[covparts(PY[ix],C[ix],S[ix]) for ix in rng.integers(0,len(donors),size=(3000,len(donors)))]
varrows=[]
for j,p in enumerate(programs):
 total=patient_parts['total'][j,j]
 for term in ['composition','within_lineage','cross']:
  fraction=patient_parts[term][j,j]/total;values=np.array([b[term][j,j]/b['total'][j,j] if b['total'][j,j]>0 else np.nan for b in boot]);lo,hi=np.nanquantile(values,[.025,.975]);varrows.append(dict(program=p,component=term,variance_contribution=patient_parts[term][j,j],fraction_of_total_variance=fraction,CI95_low=lo,CI95_high=hi,interpretation='Signed covariance contribution, not unique explained variance; cross=2Cov(C,S)'))
pd.DataFrame(varrows).to_csv(OUT/'results/patient_variance_components.tsv',sep='\t',index=False)
edge_rows=[];patient_cor={}
for term,matrix in patient_parts.items():pd.DataFrame(matrix,index=programs,columns=programs).to_csv(OUT/'results'/('patient_covariance_'+term+'.tsv'),sep='\t')
for j,k in itertools.combinations(range(6),2):
 row=dict(program_1=programs[j],program_2=programs[k],patients=len(donors))
 for term in patient_parts:
  values=[b[term][j,k] for b in boot];lo,hi=np.quantile(values,[.025,.975]);row[term+'_covariance']=patient_parts[term][j,k];row[term+'_CI95_low']=lo;row[term+'_CI95_high']=hi
 edge_rows.append(row)
pd.DataFrame(edge_rows).to_csv(OUT/'results/patient_15_edge_covariance_decomposition.tsv',sep='\t',index=False)
# Within-donor regional decomposition: composition-first reference. Reference
# type means are actual pooled nuclei of that donor, not expression imputed to
# an unobserved population. S is observed mass minus composition prediction.
region_parts=[];region_rows=[];region_cor=[]
for p in donors:
 ix=sites.index[sites.patient==p].to_numpy();mu=X[ix].sum(axis=0)/N[ix].sum(axis=0)[:,None];pref=P[ix].mean(axis=0);ref=(pref[:,None]*mu).sum(axis=0);comp=(P[ix]-pref)@mu;state=Y[ix]-P[ix]@mu
 assert np.allclose(Y[ix]-ref,comp+state,atol=1e-10)
 cp=covparts(Y[ix],comp,state);sd=np.sqrt(np.diag(cp['total']));den=sd[:,None]*sd[None,:];assert (sd>0).all();scaled={term:m/den for term,m in cp.items()};region_parts.append(scaled)
 for ri,i in enumerate(ix):
  for j,program in enumerate(programs):region_rows.append(dict(patient=p,site=sites.site.iloc[i],program=program,nuclei=int(sites.total_nuclei.iloc[i]),total_CP10K=Y[i,j],patient_reference=ref[j],composition=comp[ri,j],within_lineage_including_interaction=state[ri,j]))
 for j,k in itertools.combinations(range(6),2):region_cor.append(dict(patient=p,program_1=programs[j],program_2=programs[k],sites=len(ix),**{term:scaled[term][j,k] for term in scaled}))
pd.DataFrame(region_rows).to_csv(OUT/'results/regional_decomposition.tsv',sep='\t',index=False);pd.DataFrame(region_cor).to_csv(OUT/'results/regional_15_edges_by_patient.tsv',sep='\t',index=False)
mean={t:np.mean([d[t] for d in region_parts],axis=0) for t in region_parts[0]};assert np.allclose(mean['total'],mean['composition']+mean['within_lineage']+mean['cross'])
bix=rng.integers(0,len(donors),size=(3000,len(donors)));er=[]
for term in mean:pd.DataFrame(mean[term],index=programs,columns=programs).to_csv(OUT/'results'/('regional_standardized_covariance_'+term+'.tsv'),sep='\t')
for j,k in itertools.combinations(range(6),2):
 row=dict(program_1=programs[j],program_2=programs[k],patients=len(donors),sites=len(sites))
 for term in mean:
  arr=np.array([d[term][j,k] for d in region_parts]);bs=arr[bix].mean(axis=1);lo,hi=np.quantile(bs,[.025,.975]);row[term]=mean[term][j,k];row[term+'_CI95_low']=lo;row[term+'_CI95_high']=hi
 er.append(row)
pd.DataFrame(er).to_csv(OUT/'results/regional_15_edge_decomposition.tsv',sep='\t',index=False)
original=ROOT/'Paper2_Submission_Master_20261112/Analysis/paper2/GBM_Paper2_BiologicalDirections_Trajectory_MRI/07_discovery_coupling_geometry/consensus_coupling_matrix.tsv';frozen=pd.read_csv(original,sep='\t',index_col=0);comparison=[]
for row in er:
 j,k=row['program_1'],row['program_2'];comparison.append(dict(program_1=j,program_2=k,frozen_W=float(frozen.loc[j,k]),new_regional_raw_expression_Pearson=row['total'],scope='Descriptive different estimands; not T-W1/T-W2, no original-W validity decision'))
pd.DataFrame(comparison).to_csv(OUT/'results/frozen_W_context_only.tsv',sep='\t',index=False)
# Composition-only reconstruction with across-patient fixed type means; no
# prediction claim, and baseline information is not used as test-set labels.
diagnostics=dict(status='COMPLETED_SCOPED_COMPOSITION_STATE_RELATION_DECOMPOSITION',patients=12,anatomical_sites=len(sites),original_member_rows=len(w),broad_lineages=len(lineages),total_nuclei=int(N.sum()),patient_max_reconstruction_error=float(np.abs(PY-baseline-C-S).max()),regional_covariance_max_reconstruction_error=float(np.abs(mean['total']-mean['composition']-mean['within_lineage']-mean['cross']).max()),patient_reference='common patient-balanced p0 and within-lineage mu0; symmetric half interaction',regional_reference='within-patient pooled lineage mean; composition-first with interaction retained in state term',missing='No within-type mean imputation; regional missing captured population contributes zero measured expression mass only',measure='Original-member mean CP10K captured nuclear expression, NOT frozen F0-adjusted residual score',no_new_hypothesis_tests=True,no_communication_candidates=True,original_frozen_results_unchanged=True,seed=20261119)
(OUT/'manifests/decomposition_checks.json').write_text(json.dumps(diagnostics,indent=2));print(json.dumps(diagnostics));print(pd.DataFrame(varrows).pivot(index='program',columns='component',values='fraction_of_total_variance').to_string());print(pd.DataFrame(er)[['program_1','program_2','total','composition','within_lineage','cross']].to_string(index=False))
