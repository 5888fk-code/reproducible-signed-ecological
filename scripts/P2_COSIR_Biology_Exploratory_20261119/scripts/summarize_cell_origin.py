"""Patient-balanced exploratory attribution with explicit abundance dependence."""
from pathlib import Path
import sys,json,hashlib
OUT=Path(__file__).resolve().parents[1];ROOT=OUT.parent
sys.path.insert(0,str(ROOT/'P2_COSIR_InputCompletion_20261119/environment/python_packages'))
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import rankdata
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
QC=ROOT/'P2_COSIR_GateResolution_20261119'
config=json.loads((OUT/'00_config/exploratory_run.json').read_text())
if not (OUT/'manifests/aggregation_complete.json').exists():raise RuntimeError('Real aggregation incomplete')
weights=pd.read_csv(config['weights_source'],sep='\t');programs=['VASCULAR','HYPOXIA','IMMUNE','ECM','NEURAL','REACTIVE']
groups=pd.read_csv(OUT/'results/patient_celltype_counts.tsv',sep='\t');a=np.load(OUT/'results/patient_celltype_gene_aggregates.npz');genes=a['gene'];n=a['group_n'];expression=a['normalized_sum']/n[:,None]
assert int(n.sum())==1025329
assert np.allclose(a['normalized_sum'].sum(axis=1),10000*n,rtol=1e-6)
assert hashlib.sha256(Path(config['weights_source']).read_bytes()).hexdigest()==config['weights_sha256']
donors=sorted(groups.donor_id.unique());types=sorted(groups.annotation_coarse.unique());lookup={g:i for i,g in enumerate(genes)}
cols=[np.array([lookup[g] for g in weights.loc[weights.direction==p,'gene']]) for p in programs]
P=np.zeros((len(genes),6))
for j,ix in enumerate(cols):P[ix,j]=1/len(ix)
score=expression@P
global_gene=[];global_detection=[];proportions=[]
ratio=np.full((len(donors),len(types),6),np.nan);contribution=np.full_like(ratio,np.nan);E=np.full((len(donors),len(types),len(genes)),np.nan)
for di,d in enumerate(donors):
 ix=np.flatnonzero(groups.donor_id==d);total=n[ix].sum();global_gene.append(a['normalized_sum'][ix].sum(axis=0)/total);global_detection.append(a['detected_nuclei'][ix].sum(axis=0)/total)
 gs=global_gene[-1]@P
 for i in ix:
  ti=types.index(groups.annotation_coarse.iloc[i]);E[di,ti]=expression[i];ratio[di,ti]=score[i]/gs;contribution[di,ti]=score[i]*n[i]/(gs*total)
assert np.allclose(np.nansum(contribution,axis=1),1)
global_gene=np.asarray(global_gene);global_detection=np.asarray(global_detection)
gene_equal=np.full_like(ratio,np.nan)
for j,ix in enumerate(cols):
 denominator=global_gene[:,ix][:,None,:]
 normalized=np.divide(E[:,:,ix],denominator,out=np.full((len(donors),len(types),len(ix)),np.nan),where=denominator>0)
 with np.errstate(divide='ignore',invalid='ignore'):
  gene_equal[:,:,j]=np.log2(np.nanmean(normalized,axis=2))
gene_equal_median=np.nanmedian(gene_equal,axis=0)
rng=np.random.default_rng(20261119);boot=rng.integers(0,len(donors),size=(2000,len(donors)))
with np.errstate(divide='ignore',invalid='ignore'):
 logratio=np.log2(ratio) # True observed zeros stay -inf; absent populations stay NA.
median=np.nanmedian(logratio,axis=0)
ci=np.nanquantile(np.nanmedian(logratio[boot],axis=1),[.025,.975],axis=0,method='nearest')
# Matched genes by mean expression and detection only. This is explicitly a
# restricted exploratory null; gene length/CNA/annotation leakage not resolved.
mean=global_gene.mean(axis=0);detect=global_detection.mean(axis=0)
eligible=(mean>0)&(detect>0);members=set(weights.gene)
pool=np.flatnonzero(eligible & ~np.isin(genes,list(members)))
features=np.column_stack([np.log1p(mean),np.log(np.clip(detect,1e-8,1-1e-8)/(1-np.clip(detect,1e-8,1-1e-8)))])
features=(features-np.median(features[pool],axis=0))/np.std(features[pool],axis=0)
tree=cKDTree(features[pool]);pvals=np.full((len(types),6),np.nan);nullrows=[];random_memberships={}
for j,p in enumerate(programs):
 _,nearest=tree.query(features[cols[j]],k=50);candidates=pool[nearest];null=[];random_memberships[p]=[]
 for b in range(1000):
  selected=[]
  for row in candidates:
   available=np.setdiff1d(row,selected)
   if not len(available):raise RuntimeError('No unique matched genes')
   selected.append(int(rng.choice(available)))
  ng=E[:,:,selected].mean(axis=2);den=global_gene[:,selected].mean(axis=1)
  null.append(np.nanmedian(np.log2(np.divide(ng,den[:,None],where=den[:,None]>0)),axis=0))
  random_memberships[p].append([str(genes[g]) for g in selected])
 null=np.asarray(null);pvals[:,j]=(1+np.sum(null>=median[:,j],axis=0))/1001
 np.save(OUT/'results'/('matched_null_'+p+'.npy'),null)
 for ti,t in enumerate(types):nullrows.append(dict(program=p,cell_type=t,observed_median_log2_enrichment=median[ti,j],null_q025=np.nanquantile(null[:,ti],.025),null_q975=np.nanquantile(null[:,ti],.975),one_sided_empirical_p=pvals[ti,j],null_definition='1000 original-size random programs; mean expression/detection matched; no gene-length matching; exploratory'))
 print('BIOLOGY matched expression-source null',p,'complete',flush=True)
(OUT/'results/matched_null_gene_memberships.json').write_text(json.dumps(random_memberships))
flat=pvals.ravel();order=np.argsort(flat);m=len(flat);q=np.empty(m);q[order]=np.minimum(1,np.minimum.accumulate((flat[order]*m/np.arange(1,m+1))[::-1])[::-1]);q=q.reshape(pvals.shape)
rows=[];patientrows=[]
for ti,t in enumerate(types):
 status=groups.loc[groups.annotation_coarse==t,'cell_status'].unique()
 for j,p in enumerate(programs):
  loo_top_count=sum(int(np.nanargmax(np.nanmedian(np.delete(logratio[:,:,j],di,axis=0),axis=0)))==ti for di in range(len(donors)))
  rows.append(dict(program=p,cell_status=';'.join(status),cell_type=t,patients_with_type=int(np.isfinite(ratio[:,ti,j]).sum()),median_log2_expression_enrichment=float(median[ti,j]),patient_bootstrap_95CI_low=ci[0,ti,j],patient_bootstrap_95CI_high=ci[1,ti,j],median_capture_expression_contribution=float(np.nanmedian(contribution[:,ti,j])),gene_equalized_median_log2_enrichment=float(gene_equal_median[ti,j]),LOPO_runs_ranked_first=loo_top_count,p_matched_expression_detection_null=pvals[ti,j],q_BH_108=q[ti,j],interpretation='Original member expression, not frozen residual score or cell identity validation'))
  for di,d in enumerate(donors):patientrows.append(dict(patient=d,cell_type=t,program=p,log2_expression_enrichment=logratio[di,ti,j],capture_expression_contribution=contribution[di,ti,j]))
result=pd.DataFrame(rows);result.to_csv(OUT/'results/cell_origin_patient_balanced.tsv',sep='\t',index=False);pd.DataFrame(patientrows).to_csv(OUT/'results/cell_origin_each_patient.tsv',sep='\t',index=False);pd.DataFrame(nullrows).to_csv(OUT/'results/matched_null_summary.tsv',sep='\t',index=False)
# Broad compartment shares are about captured nuclear expression, not true
# tissue cell proportions. Patients receive equal weights.
malignant_types=set(groups.loc[groups.cell_status=='Malignant','annotation_coarse']);mi=[types.index(t) for t in malignant_types]
# An absent captured subtype has zero observed expression mass, while its
# unobserved per-cell expression remains NA. Do not propagate that NA to the
# directly observed whole-compartment mass.
malignant=np.nansum(contribution[:,mi,:],axis=1);comp=[]
for di,d in enumerate(donors):
 for j,p in enumerate(programs):comp.append(dict(patient=d,program=p,malignant_capture_expression_share=malignant[di,j],host_capture_expression_share=1-malignant[di,j]))
pd.DataFrame(comp).to_csv(OUT/'results/malignant_host_capture_contributions.tsv',sep='\t',index=False)
# Gene-level source table covers every original member, preserving shared genes.
gene_rows=[]
for t in types:
 ti=types.index(t)
 for row in weights.itertuples():
  gi=lookup[row.gene];v=E[:,ti,gi];gene_rows.append(dict(program=row.direction,gene=row.gene,cell_type=t,patient_balanced_mean_CP10K=float(np.nanmean(v)),patient_n=int(np.isfinite(v).sum())))
pd.DataFrame(gene_rows).to_csv(OUT/'results/all_original_member_gene_sources.tsv',sep='\t',index=False)
colors=['#1967BE','#E69F00','#168B3D','#747A7D','#713AB7','#009DA8']
(OUT/'figures/palette.json').write_text(json.dumps(dict(zip(programs,colors)),indent=2))
plt.rcParams.update({'font.family':'Arial','font.size':7,'axes.titlesize':8,'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False})
fig=plt.figure(figsize=(183/25.4,145/25.4));gs=fig.add_gridspec(1,2,width_ratios=[1.7,1],left=.23,right=.98,top=.83,bottom=.20,wspace=.55)
ax=fig.add_subplot(gs[0,0]);image=ax.imshow(np.clip(median,-3,3),aspect='auto',cmap='RdBu_r',norm=TwoSlopeNorm(vmin=-3,vcenter=0,vmax=3))
ax.set_xticks(range(6),['VAS','HYP','IMM','ECM','NEU','REA']);ax.set_yticks(range(len(types)),types);ax.tick_params(length=0)
ax.set_title('a  Cell-type expression enrichment',loc='left',pad=24,fontweight='bold')
for j,c in enumerate(colors):ax.plot(j,-.9,'s',color=c,markersize=4,clip_on=False)
cb=fig.colorbar(image,ax=ax,orientation='horizontal',fraction=.045,pad=.085,extend='both');cb.set_label('Patient median log2 expression enrichment')
bx=fig.add_subplot(gs[0,1]);means=np.mean(malignant,axis=0)
bx.barh(np.arange(6),means,color='#1967BE',height=.48,label='Malignant')
bx.barh(np.arange(6),1-means,left=means,color='#D9DDE3',height=.48,label='Host / TME')
for j in range(6):bx.scatter(malignant[:,j],np.repeat(j,12)+np.linspace(-.17,.17,12),s=9,color='white',edgecolor='#222222',linewidth=.4,zorder=3)
bx.set_yticks(range(6),['VAS','HYP','IMM','ECM','NEU','REA']);bx.invert_yaxis();bx.set_xlim(0,1);bx.set_xticks([0,.5,1],['0','50','100']);bx.set_xlabel('Captured expression contribution (%)');bx.set_title('b  Malignant / host origin',loc='left',pad=24,fontweight='bold');bx.legend(loc='lower left',bbox_to_anchor=(0,1.005),ncol=2,frameon=False,fontsize=6,handlelength=1,columnspacing=.6)
fig.text(.23,.97,'Original-member RNA expression · 12 patients · exploratory',fontsize=8,fontweight='bold')
fig.text(.23,.035,'Patient is the replicate. Dots: patients; bars: patient means.\nCaptured expression fractions depend on abundance. Heatmap clipped at ±3.',fontsize=6,color='#5F6368')
for ext in ['pdf','svg','png']:fig.savefig(OUT/'figures'/('CellOrigin_Exploratory.'+ext),dpi=300)
plt.close(fig)
tops=[]
for p in programs:
 sub=result[result.program==p].sort_values('median_log2_expression_enrichment',ascending=False)
 for row in sub.head(3).itertuples():tops.append(f"| {p} | {row.cell_type} | {row.median_log2_expression_enrichment:.2f} | {row.patients_with_type} | {row.q_BH_108:.3g} |")
manifest=[]
for folder in ['scripts','00_config','results','figures']:
 for p in sorted((OUT/folder).glob('*')):
  if p.is_file():
   h=hashlib.sha256()
   with p.open('rb') as f:
    for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
   manifest.append(dict(path=p.relative_to(OUT).as_posix(),bytes=p.stat().st_size,sha256=h.hexdigest()))
(OUT/'manifests/analysis_output_sha256.json').write_text(json.dumps(manifest,indent=2))
print(result.sort_values(['program','median_log2_expression_enrichment'],ascending=[True,False]).groupby('program').head(2)[['program','cell_type','median_log2_expression_enrichment','q_BH_108']].to_string(index=False),flush=True)
