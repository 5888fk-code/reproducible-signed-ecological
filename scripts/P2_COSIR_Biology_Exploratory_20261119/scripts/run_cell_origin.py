"""Exploratory real-data cell origin; no refitting of Paper2 frozen objects."""
from pathlib import Path
import sys,json,hashlib,datetime,time
OUT=Path(__file__).resolve().parents[1];ROOT=OUT.parent
QC=ROOT/'P2_COSIR_GateResolution_20261119'
sys.path[:0]=[str(ROOT/'P2_COSIR_InputCompletion_20261119/environment/python_packages'),str(QC/'scripts')]
import numpy as np,pandas as pd,h5py
from scipy import sparse
import pyarrow as pa,pyarrow.parquet as pq
from indexed_gzip_reader import IndexedGzipReader
for d in ['00_config','results','figures','logs','manifests']: (OUT/d).mkdir(exist_ok=True,parents=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def col(g,k):
 x=g[k]
 if isinstance(x,h5py.Group):return np.asarray([str(v.decode() if isinstance(v,bytes) else v) for v in x['categories'][:]])[x['codes'][:]]
 return np.asarray([v.decode() if isinstance(v,bytes) else str(v) for v in x[:]])
q=json.loads((QC/'00_audit/canonical_snRNA_input_QC.json').read_text())
if q['status']!='CANONICAL_INPUT_QC_COMPLETED_NOT_GLOBAL_G1_PASS':raise RuntimeError('Canonical input QC unavailable')
meta=pd.read_parquet(QC/'02_processed/canonical_snRNA_annotation_metadata.parquet')
keys=['donor_id','cell_status','annotation_coarse']
group=pd.MultiIndex.from_frame(meta[keys]);codes,levels=pd.factorize(group,sort=True);groups=levels.to_frame(index=False);groups.columns=keys
counts=np.bincount(codes);groups['nuclei_n']=counts;groups.to_csv(OUT/'results/patient_celltype_counts.tsv',sep='\t',index=False)
base=ROOT/'Paper2_Submission_Master_20261112/Analysis/paper2/GBM_Paper2_BiologicalDirections_Trajectory_MRI/02_freeze'
weights_path=base/'mechanism_direction_weights.tsv';w=pd.read_csv(weights_path,sep='\t')
programs=['VASCULAR','HYPOXIA','IMMUNE','ECM','NEURAL','REACTIVE']
config=dict(analysis_class='EXPLORATORY_USER_AUTHORIZED',authorization='2026-11-19 user requested immediate biological analysis without waiting for all route gates',source_sha256=q['source_sha256'],source=q['source'],weights_source=str(weights_path),weights_sha256=sha(weights_path),input_slot='X',normalization='per nucleus counts / observed gene library *10000; additive original-member weighted mean',inferential_unit='patient; nuclei not independent biological replicates',chunk_nuclei=2000,all_patients=True,pilot_confirmation_split='Not a blinded confirmation; all12 descriptive/exploratory',forbidden_claims=['causality','confirmed membrane contact','full frozen residual Q from protein','new independent-patient validation with unknown overlap'],timestamp=datetime.datetime.now(datetime.timezone.utc).isoformat())
(OUT/'00_config/exploratory_run.json').write_text(json.dumps(config,indent=2))
start=time.monotonic();writer=None
with IndexedGzipReader(Path(q['source']),progress=lambda a,b:print('reading real RNA source',round(a/1024**3),'GiB',flush=True)) as reader:
 with h5py.File(reader,'r') as f:
  genes=col(f['var'],'SYMBOL');lookup={g:i for i,g in enumerate(genes)}
  missing=sorted(set(w.gene)-set(lookup))
  if missing:raise RuntimeError('Original member genes absent: '+str(missing))
  mat=np.zeros((len(genes),6))
  for j,p in enumerate(programs):
   sub=w[w.direction==p]
   if (sub.weight<0).any():raise RuntimeError('Negative original membership requires separate attribution definition')
   for row in sub.itertuples():mat[lookup[row.gene],j]=row.weight/sub.weight.sum()
  csr=f['X'];shape=tuple(csr.attrs['shape']);ptr=csr['indptr'][:]
  if shape!=(len(meta),len(genes)):raise RuntimeError('Shape/metadata mismatch')
  sums=np.zeros((len(groups),len(genes)));raws=np.zeros_like(sums);detect=np.zeros_like(sums)
  checks=[]
  for lo in range(0,len(meta),2000):
   hi=min(lo+2000,len(meta));a,b=int(ptr[lo]),int(ptr[hi]);values=csr['data'][a:b];indices=csr['indices'][a:b]
   if not np.isfinite(values).all() or (values<0).any():raise RuntimeError('Nonfinite/negative RNA count encountered')
   x=sparse.csr_matrix((values,indices,ptr[lo:hi+1]-a),shape=(hi-lo,len(genes)));x.sum_duplicates();x.eliminate_zeros()
   library=np.asarray(x.sum(axis=1)).ravel()
   if (library<=0).any():raise RuntimeError('Nonpositive library')
   if not np.allclose(library,meta.total_counts.iloc[lo:hi],atol=1e-6,rtol=1e-7):raise RuntimeError('Observed library disagrees with metadata')
   if not np.allclose(values,np.rint(values),atol=1e-8,rtol=0):raise RuntimeError('Noninteger counts')
   unique,local=np.unique(codes[lo:hi],return_inverse=True)
   selector=sparse.csr_matrix((np.ones(hi-lo),(local,np.arange(hi-lo))),shape=(len(unique),hi-lo))
   norm=x.multiply((10000/library)[:,None]).tocsr()
   raws[unique]+=np.asarray((selector@x).toarray());sums[unique]+=np.asarray((selector@norm).toarray())
   det=x.copy();det.data=np.ones(len(det.data));detect[unique]+=(selector@det).toarray()
   score=np.asarray(norm@mat)
   frame=meta.iloc[lo:hi][['source_row_index','donor_id','cell_status','annotation_coarse','annotation_granular','CNV_signal_mean','cnv_corr']].reset_index(drop=True).copy()
   frame['gene_library']=library
   for j,p in enumerate(programs):frame[p]=score[:,j]
   table=pa.Table.from_pandas(frame,preserve_index=False)
   if writer is None:writer=pq.ParquetWriter(OUT/'results/original_program_per_nucleus.parquet',table.schema,compression='zstd')
   writer.write_table(table)
   if lo%50000==0:print('BIOLOGY aggregated nuclei',hi,'/',len(meta),'elapsed_min',round((time.monotonic()-start)/60,1),flush=True)
  writer.close();writer=None
  np.savez_compressed(OUT/'results/patient_celltype_gene_aggregates.npz',gene=genes,normalized_sum=sums,raw_sum=raws,detected_nuclei=detect,group_n=counts)
  expression=sums/counts[:,None];scores=expression@mat
  records=[]
  for i,g in groups.iterrows():
   for j,p in enumerate(programs):records.append(dict(group_index=i,**g.to_dict(),program=p,mean_member_expression_CP10K=float(scores[i,j]),member_n=int((w.direction==p).sum())))
  pd.DataFrame(records).to_csv(OUT/'results/patient_celltype_program_expression.tsv',sep='\t',index=False)
  done=dict(status='COMPLETED_EXPLORATORY_CELL_ORIGIN_AGGREGATION',nuclei=len(meta),patients=int(meta.donor_id.nunique()),genes=len(genes),groups=len(groups),all_nuclei_count_values_finite_nonnegative_integer=True,all_nuclei_library_matches=True,elapsed_seconds=time.monotonic()-start,source_sha256=q['source_sha256'],original_memberships_unchanged=True,confirmation_claim=False)
  (OUT/'manifests/aggregation_complete.json').write_text(json.dumps(done,indent=2));print(json.dumps(done),flush=True)
