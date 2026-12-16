import os
import csv,hashlib,json,math,shutil
from pathlib import Path
from collections import defaultdict
import numpy as np
ROOT=Path(__file__).resolve().parent.parent;BASE=ROOT.parent;SCI=BASE/'GBM_Paper2_BiologicalDirections_Trajectory_MRI'
NAMES=['VASCULAR','HYPOXIA','IMMUNE','ECM','NEURAL','REACTIVE'];REG=[]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def rows(p):
 with Path(p).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter='\t'))
def source(id,rel,variable,unit,role,copy=True):
 p=SCI/rel;dest=ROOT/'data'/f'{id}_{p.name}'
 if copy:shutil.copy2(p,dest)
 r=dict(id=id,path=str(p),sha256=sha(p),dataset='frozen Paper2 discovery',cohort='33patients/41sections',variable=variable,unit=unit,statisticalRole=role,transformation='read frozen records; no scientific refitting',missingDataHandling='no new imputation or exclusion')
 if copy:r['localCopy']=str(dest.relative_to(ROOT)).replace('\\','/')
 REG.append(r)
 return rows(p) if p.suffix=='.tsv' else None
source('D01','06_discovery_spatial_reproducibility/discovery_mechanism_scores.rds','d8measured scores, barcodes and coordinates','spot; pixel; residual projection score','source of displayed maps',copy=False)
patient=source('D02','06_discovery_spatial_reproducibility/mechanism_spatial_metrics_patient.tsv','patient mean section Moran at k4/6/8/10','patient','all-patient inference and sensitivity')
section=source('D03','06_discovery_spatial_reproducibility/mechanism_spatial_metrics_section.tsv','section-level Moran and spot counts','section','representative rule; verify patient aggregation')
criteria=source('D04','06_discovery_spatial_reproducibility/mechanism_patient_reproducibility_criteria.tsv','positive fraction, patient median and counts','patient; Moran I','frozen cohort criteria')
nullsum=source('D05','06_discovery_spatial_reproducibility/mechanism_patient_spatial_null_summary.tsv','observed cohort medians, q99 and raw empiricalP','cohort-median Moran I','hierarchical spatial null summary')
null=source('D06','13_nulls/spatial_reproducibility_null.tsv','all hierarchical null replicates','cohort-median Moran I','within-section permutation then section-mean patient and cohort median')
bootsum=source('D07','06_discovery_spatial_reproducibility/mechanism_patient_bootstrap_summary.tsv','stored95%bootstrap quantiles','median patient Moran I','patient resampling uncertainty')
boot=source('D08','06_discovery_spatial_reproducibility/mechanism_patient_bootstrap.tsv','all1000patient-bootstrap replicates/program','patient resample','verify stored percentile interval')
manifest=source('D09','01_manifests/discovery_patient_section_manifest.tsv','included patients,sections,spots','patient;section;spot','deduplicated discovery membership')
source('D10','00_config/paper2_constants.yml','d8,k6,k4/8/10 and null counts','dimension;neighbor count','frozen primary/sensitivity rules')
source('D11','00_config/random_seeds.yml','spatial null and patient bootstrap seeds','seed','archived provenance; no new random draws')
source('D12','R/06_discovery_spatial_reproducibility.R','spatial metrics/null/aggregation/bootstrap implementation','Rsource','statistical definitions')
source('D13','R/05_discovery_scores.R','score projection and barcode alignment implementation','Rsource','frozen score provenance')
source('D14','R/00_shared.R','directed row-normalized kNN/Moran/P/type7 definitions','Rsource','mathematical definitions')
source('D15','02_freeze/mechanism_direction_gene_sets.tsv','six predefinedprograms','gene;program','identity, no definition change')
source('D16','06_discovery_spatial_reproducibility/mechanism_score_section_summary.tsv','frozen per-section score means and SD','score','verify exported values')
main=rows(ROOT/'data/main_section_spot_scores.tsv');ranking=rows(ROOT/'data/section_selection_ranking.tsv');reps=rows(ROOT/'data/source_representatives.tsv')
assert len(main)==1298 and main[0]['cohort']=='GSE242352' and main[0]['section']==os.environ["P2_RANKED_SECTION"]
assert len({r['barcode'] for r in main})==1298 and len(ranking)==41 and len(reps)==4
inventory=rows(ROOT/'data/score_store_inventory.tsv')
assert len(inventory)==41 and sum(int(r['n_spots']) for r in inventory)==95014
assert ranking[0]['section']==os.environ["P2_RANKED_SECTION"]
assert len(patient)==198 and len({r['patient'] for r in patient})==33 and len(section)==246
included=[r for r in manifest if r['analysis_include'].upper()=='TRUE']
assert len(included)==41 and len({r['patient'] for r in included})==33 and sum(int(r['n_spots_raw']) for r in included)==95014
# Reproduce section means within patient from the frozen section table.
lookup=defaultdict(list)
for r in section:lookup[r['patient'],r['mechanism']].append(r)
for r in patient:
 ss=lookup[r['patient'],r['mechanism']]
 assert len(ss)==int(r['n_sections'])
 for k in [4,6,8,10]:assert abs(np.mean([float(z[f'Moran_k{k}']) for z in ss])-float(r[f'patient_Moran_k{k}']))<1e-12
ns={r['mechanism']:r for r in nullsum};bs={r['mechanism']:r for r in bootsum};cr={r['mechanism']:r for r in criteria}
programs=[]
for p in NAMES:
 pp=[r for r in patient if r['mechanism']==p];assert len(pp)==33
 vals=np.array([float(r['patient_Moran_k6']) for r in pp]);med=float(np.median(vals))
 nv=np.array([float(r['null_median_patient_Moran']) for r in null if r['mechanism']==p])
 bv=np.array([float(r['bootstrap_median_patient_Moran']) for r in boot if r['mechanism']==p])
 assert len(nv)==len(bv)==1000 and np.isfinite(nv).all() and np.isfinite(bv).all()
 q99=float(np.quantile(nv,.99,method='linear'));q95=float(np.quantile(nv,.95,method='linear'));pv=(1+int((nv>=med).sum()))/1001
 lo,hi=map(float,np.quantile(bv,[.025,.975],method='linear'))
 for calc,ref in [(med,float(ns[p]['observed'])),(med,float(cr[p]['median_patient_Moran'])),(q99,float(ns[p]['null_q99'])),(q95,float(ns[p]['null_q95'])),(pv,float(ns[p]['empirical_P'])),(lo,float(bs[p]['boot_q025'])),(hi,float(bs[p]['boot_q975']))]:assert abs(calc-ref)<1e-12,(p,calc,ref)
 assert (vals>0).all() and float(cr[p]['frac_patients_Moran_positive'])==1
 km=[float(np.median([float(r[f'patient_Moran_k{k}']) for r in pp])) for k in [4,6,8,10]]
 programs.append(dict(program=p,patients=[dict(patient=r['patient'],I=float(r['patient_Moran_k6'])) for r in sorted(pp,key=lambda r:r['patient'])],median=med,bootstrap95=[lo,hi],nullQ99=q99,rawP=pv,nullB=1000,bootstrapB=1000,kMedians=km,minPatient=float(vals.min()),maxPatient=float(vals.max())))
scores=np.array([[float(r[p]) for p in NAMES] for r in main]);xy=np.array([[float(r['pxl_col']),float(r['pxl_row'])] for r in main])
assert np.isfinite(scores).all() and np.isfinite(xy).all()
qlim=float(np.quantile(np.abs(scores),.95,method='linear'));lim=float(math.ceil(qlim))
dist=np.sum((xy[:,None,:]-xy[None,:,:])**2,axis=2);np.fill_diagonal(dist,np.inf)
median_nn=float(np.median(np.sqrt(np.min(dist,axis=1))))
bbox=[float(xy[:,0].min()),float(xy[:,1].min()),float(xy[:,0].max()),float(xy[:,1].max())]
scale=min((500-20)/(bbox[2]-bbox[0]),(380-20)/(bbox[3]-bbox[1]));radius=.42*median_nn*scale
assert radius>0
# Independent Moran calculation using the original FNN neighbor identities.
nnrows=rows(ROOT/'data/main_section_k6_neighbors.tsv');assert [r['barcode'] for r in nnrows]==[r['barcode'] for r in main]
neighbors=np.array([[int(r[f'neighbor_{j}'])-1 for j in range(1,7)] for r in nnrows])
for i,p in enumerate(NAMES):
 z=scores[:,i]-scores[:,i].mean();calc=float(np.sum(z*np.mean(z[neighbors],axis=1))/np.sum(z*z))
 ref=[r for r in section if r['cohort']==main[0]['cohort'] and r['section']==main[0]['section'] and r['mechanism']==p][0]
 assert abs(calc-float(ref['Moran_k6']))<1e-12
# Selection verified independently against all frozen section metrics.
srank=[]
for cohort,patient_id,sec in sorted({(r['cohort'],r['patient'],r['section']) for r in section}):
 rr=[r for r in section if r['cohort']==cohort and r['section']==sec]
 assert len(rr)==6
 srank.append(dict(cohort=cohort,patient=patient_id,section=sec,value=float(np.mean([abs(float(r['Moran_k6'])) for r in rr]))))
srank.sort(key=lambda r:(-r['value'],r['cohort'],r['section']))
assert [(r['cohort'],r['section']) for r in srank]==[(r['cohort'],r['section']) for r in ranking]
clipped=[dict(program=p,below=int((scores[:,i]<-lim).sum()),above=int((scores[:,i]>lim).sum()),min=float(scores[:,i].min()),max=float(scores[:,i].max())) for i,p in enumerate(NAMES)]
data=dict(programs=programs,mainSection=dict(cohort=main[0]['cohort'],patient=main[0]['patient'],section=main[0]['section'],spots=len(main),n_genes=int(main[0]['n_genes']),n_genes_usable=int(main[0]['n_genes_usable']),selectionMeanAbsMoran=float(ranking[0]['mean_absolute_Moran_k6'])),spots=[dict(barcode=r['barcode'],x=float(r['pxl_col']),y=float(r['pxl_row']),scores=[float(r[p]) for p in NAMES]) for r in main],bbox=bbox,pooledAbsScoreQ95=qlim,colorLimit=lim,colorClipping=clipped,medianNearestNeighborPixels=median_nn,mapScale=scale,mapRadius=radius,coordinateUnit='uncalibrated image pixels',orientation='pxl_col rightward; pxl_row downward; uniform scale and translation only',primaryD=8,primaryK=6,sensitivityK=[4,6,8,10],discoveryCounts=dict(patients=33,sections=41,spots=95014))
pal=BASE/'Figure1_CNS_Revision_20261030/PALETTE_TOKENS.json';shutil.copy2(pal,ROOT/'PALETTE_TOKENS.json')
REG.append(dict(id='S01',path=str(pal),sha256=sha(pal),dataset='Figure1 visual master',cohort='all',variable='program identity and signed-value palette',unit='HEX',statisticalRole='visual semantics',transformation='exact copy',missingDataHandling='none'))
for id,rel,role in [('N01','data/main_section_spot_scores.tsv','exact exported barcode-aligned measured maps'),('N02','data/main_section_k6_neighbors.tsv','originalFNNk6neighbors, selectedMoran verified against freeze'),('N03','data/section_selection_ranking.tsv','deterministic source ranking'),('N04','data/source_representatives.tsv','one representative per source'),('N05','data/score_store_inventory.tsv','source RDS41section inventory'),('S02','src/export_spatial_scores.R','read-only frozen export and selection verification')]:
 p=ROOT/rel;REG.append(dict(id=id,path=str(p),sha256=sha(p),localCopy=rel,dataset='export from D01/D03',cohort='discovery',variable=role,unit='pixel;score;section',statisticalRole='reproducible map provenance',transformation='src/export_spatial_scores.R; no score re-estimation',missingDataHandling='none'))
(ROOT/'DATA_REGISTRY.json').write_text(json.dumps(REG,ensure_ascii=False,indent=2),encoding='utf-8')
(ROOT/'data/plot_data.json').write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')
with (ROOT/'data/Figure4_patient_source_data.tsv').open('w',encoding='utf-8',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['program','patient','Moran_I_k6'])
 for p in programs:
  for r in p['patients']:w.writerow([p['program'],r['patient'],r['I']])
with (ROOT/'data/Figure4_summary_source_data.tsv').open('w',encoding='utf-8',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['program','median_I_k6','bootstrap_q025','bootstrap_q975','hierarchical_null_q99','raw_empirical_P','median_I_k4','median_I_k6','median_I_k8','median_I_k10'])
 for p in programs:w.writerow([p['program'],p['median'],*p['bootstrap95'],p['nullQ99'],p['rawP'],*p['kMedians']])
protected=[]
for fd in ['Figure1_CNS_Revision_20261030','Figure2_CNS_Revision_20261030','Figure3_CNS_Revision_20261030','Figure3_CNS_Revision_20261030_v2','Figure3_CNS_Revision_20261030_v3']:
 for r in json.loads((BASE/fd/'DELIVERY_SHA256.json').read_text(encoding='utf-8-sig')):
  p=BASE/fd/r['file'];assert sha(p)==r['sha256'];protected.append(dict(path=str(p),sha256=r['sha256']))
for r in json.loads((BASE/'Paper2_FigureDesign_50Paper_20261030/UNCHANGED_SOURCE_HASHES.json').read_text(encoding='utf-8-sig')):
 assert sha(r['path'])==r['sha256'];protected.append(r)
(QA:=ROOT/'qa')
(QA/'PROTECTED_SOURCE_HASHES.json').write_text(json.dumps(protected,ensure_ascii=False,indent=2),encoding='utf-8')
(QA/'DATA_CHECKS.json').write_text(json.dumps(dict(patientAggregationVerified=True,bootstrapQuantilesVerified=True,spatialNullQuantilesAndPVerified=True,selectedMapMoranIndependentlyVerified=True,selectionRankingVerified=True,allPatientPrimaryIPositive=True,clippedColors=clipped,scoreLimit=lim,pooledQ95=qlim,mapRadius=radius,sourceRecords=len(REG),protectedFiles=len(protected)),indent=2),encoding='utf-8')
print(json.dumps(dict(mainSection=data['mainSection'],bbox=bbox,colorLimit=lim,scoreQ95=qlim,radius=radius,medianNN=median_nn,programs=[{k:p[k] for k in ['program','median','bootstrap95','nullQ99','kMedians']} for p in programs],sourceRecords=len(REG),protectedFiles=len(protected)),indent=2))

