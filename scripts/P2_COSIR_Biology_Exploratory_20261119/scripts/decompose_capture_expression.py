"""Descriptive composition/within-broad-lineage decomposition; not RNA-Q."""
from pathlib import Path
import numpy as np,pandas as pd,json
OUT=Path(__file__).resolve().parents[1];QC=OUT.parent/'P2_COSIR_GateResolution_20261119'
tab=pd.read_csv(OUT/'results/patient_celltype_program_expression.tsv',sep='\t')
ontology=pd.read_csv(QC/'00_audit/D01_author_ontology_and_input_counts.tsv',sep='\t')
mapper=ontology[['cell_status','annotation_coarse','primary_broad_lineage']].drop_duplicates()
if mapper.duplicated(['cell_status','annotation_coarse']).any():raise RuntimeError('Ambiguous source ontology')
tab=tab.merge(mapper,on=['cell_status','annotation_coarse'],how='left',validate='many_to_one')
if tab.primary_broad_lineage.isna().any():raise RuntimeError('Unmapped author population')
tab['expression_mass']=tab.nuclei_n*tab.mean_member_expression_CP10K
agg=tab.groupby(['donor_id','primary_broad_lineage','program'],as_index=False).agg(nuclei_n=('nuclei_n','sum'),expression_mass=('expression_mass','sum'))
agg['within_lineage_mean']=agg.expression_mass/agg.nuclei_n
donors=sorted(agg.donor_id.unique());lineages=sorted(agg.primary_broad_lineage.unique());programs=['VASCULAR','HYPOXIA','IMMUNE','ECM','NEURAL','REACTIVE']
rows=[]
for prog in programs:
 d=agg[agg.program==prog];n=d.pivot(index='donor_id',columns='primary_broad_lineage',values='nuclei_n').reindex(index=donors,columns=lineages);mu=d.pivot(index='donor_id',columns='primary_broad_lineage',values='within_lineage_mean').reindex(index=donors,columns=lineages)
 if n.isna().any().any() or mu.isna().any().any():raise RuntimeError('Broad population absent: decomposition not evaluable, no zero imputation')
 p=n.to_numpy()/n.to_numpy().sum(axis=1)[:,None];mu=mu.to_numpy()
 for i,donor in enumerate(donors):
  others=np.arange(len(donors))!=i;pref=p[others].mean(axis=0);muref=mu[others].mean(axis=0)
  observed=float(np.sum(p[i]*mu[i]));reference=float(np.sum(pref*muref))
  composition=(p[i]-pref)*(mu[i]+muref)/2;within=(mu[i]-muref)*(p[i]+pref)/2
  if not np.isclose(composition.sum()+within.sum(),observed-reference,atol=1e-9):raise RuntimeError('Additive identity failed')
  for k,lineage in enumerate(lineages):rows.append(dict(patient=donor,program=prog,lineage=lineage,observed_total_CP10K=observed,LOPO_reference_total_CP10K=reference,captured_nuclei_fraction=p[i,k],within_lineage_mean_CP10K=mu[i,k],composition_contribution_CP10K=composition[k],within_lineage_contribution_CP10K=within[k]))
out=pd.DataFrame(rows);out.to_csv(OUT/'results/broad_lineage_composition_expression_decomposition.tsv',sep='\t',index=False)
tot=out.groupby(['patient','program'],as_index=False).agg(composition=('composition_contribution_CP10K','sum'),within_lineage=('within_lineage_contribution_CP10K','sum'),observed=('observed_total_CP10K','first'),reference=('LOPO_reference_total_CP10K','first'))
tot['sum_reconstruction_error']=tot.composition+tot.within_lineage-(tot.observed-tot.reference)
tot.to_csv(OUT/'results/patient_composition_expression_decomposition.tsv',sep='\t',index=False)
summary=[]
for prog in programs:
 d=tot[tot.program==prog];c=np.abs(d.composition);s=np.abs(d.within_lineage);fraction=np.divide(c,c+s,out=np.full(len(c),np.nan),where=(c+s)>0)
 summary.append(dict(program=prog,patient_n=len(d),median_absolute_composition_CP10K=float(np.median(c)),median_absolute_within_lineage_CP10K=float(np.median(s)),median_absolute_composition_fraction=float(np.nanmedian(fraction)),patients_with_opposing_components=int(((d.composition*d.within_lineage)<0).sum())))
pd.DataFrame(summary).to_csv(OUT/'results/composition_expression_summary.tsv',sep='\t',index=False)
