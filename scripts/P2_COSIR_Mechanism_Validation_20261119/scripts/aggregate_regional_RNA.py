"""Regional real-RNA aggregation for mechanistic hypotheses; no model refit."""
from pathlib import Path
import sys,json,hashlib,time
OUT=Path(__file__).resolve().parents[1];ROOT=OUT.parent;QC=ROOT/'P2_COSIR_GateResolution_20261119'
sys.path[:0]=[str(ROOT/'P2_COSIR_InputCompletion_20261119/environment/python_packages'),str(QC/'scripts')]
import numpy as np,pandas as pd,h5py
from scipy import sparse
from indexed_gzip_reader import IndexedGzipReader
for d in ['00_config','inputs','results','reports','figures','logs','manifests']: (OUT/d).mkdir(parents=True,exist_ok=True)
meta=pd.read_parquet(QC/'02_processed/canonical_snRNA_annotation_metadata.parquet')
keys=['donor_id','site_id','cell_status','annotation_coarse'];codes,levels=pd.factorize(pd.MultiIndex.from_frame(meta[keys]),sort=True);groups=levels.to_frame(index=False);groups.columns=keys;n=np.bincount(codes);groups['nuclei_n']=n
for k in ['total_counts','CNV_signal_mean','cnv_corr']:
 v=meta[k].to_numpy(float);good=np.isfinite(v);groups['mean_'+k]=np.bincount(codes[good],weights=v[good],minlength=len(groups))/np.bincount(codes[good],minlength=len(groups))
groups.to_csv(OUT/'results/regional_celltype_groups.tsv',sep='\t',index=False)
q=json.loads((QC/'00_audit/canonical_snRNA_input_QC.json').read_text());start=time.monotonic()
with IndexedGzipReader(Path(q['source']),progress=lambda a,b:print('Reading official source',round(a/1024**3),'GiB',flush=True)) as r:
 with h5py.File(r,'r') as f:
  genes=np.array([x.decode() if isinstance(x,bytes) else str(x) for x in f['var/SYMBOL'][:]])
  shape=tuple(f['X'].attrs['shape']);m=f['X'];ptr=m['indptr'][:]
  sums=np.zeros((len(groups),len(genes)),dtype=np.float64);raw=np.zeros_like(sums);detected=np.zeros((len(groups),len(genes)),dtype=np.uint32)
  # Optional selected receptor complexes: exact within-nucleus AND detection.
  cp=OUT/'inputs/selected_candidate_components.json';complexes=json.loads(cp.read_text()) if cp.exists() else {}
  lookup={g:i for i,g in enumerate(genes)};co_detect={k:np.zeros(len(groups),dtype=np.uint32) for k in complexes}
  for lo in range(0,len(meta),2000):
   hi=min(lo+2000,len(meta));a,b=int(ptr[lo]),int(ptr[hi]);values=m['data'][a:b];ix=m['indices'][a:b]
   x=sparse.csr_matrix((values,ix,ptr[lo:hi+1]-a),shape=(hi-lo,len(genes)));x.sum_duplicates();x.eliminate_zeros()
   library=np.asarray(x.sum(axis=1)).ravel()
   if not np.isfinite(values).all() or (values<0).any() or (library<=0).any():raise RuntimeError('Invalid real count block')
   unique,local=np.unique(codes[lo:hi],return_inverse=True);selector=sparse.csr_matrix((np.ones(hi-lo),(local,np.arange(hi-lo))),shape=(len(unique),hi-lo))
   norm=x.multiply((10000/library)[:,None]).tocsr();sums[unique]+=(selector@norm).toarray();raw[unique]+=(selector@x).toarray()
   d=x.copy();d.data=np.ones(len(d.data));detected[unique]+=(selector@d).toarray().astype(np.uint32)
   for name,members in complexes.items():
    if any(g not in lookup for g in members):continue
    co=np.asarray((x[:,[lookup[g] for g in members]]>0).sum(axis=1)).ravel()==len(members)
    co_detect[name]+=np.bincount(codes[lo:hi],weights=co,minlength=len(groups)).astype(np.uint32)
   if lo%100000==0:print('Regional biology aggregated',hi,'/',len(meta),'elapsed_min',round((time.monotonic()-start)/60,1),flush=True)
  assert np.allclose(sums.sum(axis=1),10000*n,rtol=1e-6)
  np.savez_compressed(OUT/'results/regional_RNA_aggregates.npz',genes=genes,normalized_sum=sums,raw_sum=raw,detected_nuclei=detected,group_n=n)
  pd.DataFrame(co_detect).to_csv(OUT/'results/receptor_complex_co_detection.tsv',sep='\t',index=False)
  (OUT/'manifests/regional_aggregation_complete.json').write_text(json.dumps(dict(status='COMPLETE',patients=int(meta.donor_id.nunique()),anatomical_sites=len(meta[['donor_id','site_id']].drop_duplicates()),groups=len(groups),nuclei=len(meta),source_sha256=q['source_sha256'],complexes_evaluated=list(complexes),elapsed_minutes=(time.monotonic()-start)/60),indent=2));print('REGIONAL_AGGREGATION_COMPLETE',flush=True)
