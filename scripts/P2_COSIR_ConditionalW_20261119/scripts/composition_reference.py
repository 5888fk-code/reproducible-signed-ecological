from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import nnls
class CompositionReference:
 def __init__(self,root,annotation='broad'):
  b=root/'P2_COSIR_Biology_Exploratory_20261119';q=root/'P2_COSIR_GateResolution_20261119';a=np.load(b/'results/patient_celltype_gene_aggregates.npz');self.genes=a['gene'];rs=a['normalized_sum'];rd=a['detected_nuclei'];n=a['group_n'];m=pd.read_csv(b/'results/patient_celltype_counts.tsv',sep='\t');onto=pd.read_csv(q/'00_audit/D01_author_ontology_and_input_counts.tsv',sep='\t');m=m.merge(onto[['cell_status','annotation_coarse','primary_broad_lineage']].drop_duplicates(),on=['cell_status','annotation_coarse'],how='left',validate='many_to_one');self.types=sorted(m.primary_broad_lineage.unique());self.donors=sorted(m.donor_id.unique());self.prof=[];self.det=[]
  if annotation=='coarse':
   m['primary_broad_lineage']=m.annotation_coarse;self.types=sorted(m.primary_broad_lineage.unique())
  for p in self.donors:
   pp=[];dd=[]
   for ct in self.types:
    ix=m.index[(m.donor_id==p)&(m.primary_broad_lineage==ct)];nn=n[ix].sum();pp.append(rs[ix].sum(axis=0)/nn if nn>0 else np.full(len(self.genes),np.nan));dd.append(rd[ix].sum(axis=0)/nn if nn>0 else np.full(len(self.genes),np.nan))
   self.prof.append(pp);self.det.append(dd)
  self.prof=np.asarray(self.prof);self.det=np.asarray(self.det);self.sig=np.nanmean(self.prof,axis=0);self.detection=np.nanmean(self.det,axis=0)
  self.frozen=set(pd.read_csv(root/'P2_COSIR_Phase1_20261119/00_audit/projected_coefficients_d8_inspected.tsv',sep='\t').gene);self.members=pd.read_csv(root/'Paper2_Submission_Master_20261112/Analysis/paper2/GBM_Paper2_BiologicalDirections_Trajectory_MRI/02_freeze/mechanism_direction_weights.tsv',sep='\t');self.lookup={g:i for i,g in enumerate(self.genes)}
 def select(self,available,close=False):
  mean=self.sig.mean(axis=0);specificity=(self.sig+.01)/(mean+.01);good=(mean>=.05)&(self.detection.mean(axis=0)>=.05)&~np.isin(self.genes,list(self.frozen))&np.isin(self.genes,list(available))
  if close:
   profiles=np.column_stack([self.sig[:,[self.lookup[g] for g in t.gene]].mean(axis=1) for _,t in self.members.groupby('direction')]);x=self.sig-self.sig.mean(axis=0);y=profiles-profiles.mean(axis=0);den=np.linalg.norm(x,axis=0)[:,None]*np.linalg.norm(y,axis=0)[None,:];cor=np.divide(x.T@y,den,out=np.zeros((len(self.genes),6)),where=den>0);good&=(np.abs(cor).max(axis=1)<=.9)
  chosen=set()
  for k in range(len(self.types)):
   pool=np.flatnonzero(good&(self.detection[k]>=.05));chosen.update(pool[np.argsort(-specificity[k,pool],kind='stable')[:100]].tolist())
  return np.array(sorted(chosen))
 def infer(self,counts,available_lookup,markers,regularization=False):
  library=np.asarray(counts.sum(axis=1)).ravel();use=[available_lookup[self.genes[g]] for g in markers];X=counts[:,use].toarray()*(10000/library)[:,None];G=self.sig[:,markers].T;weight=1/np.sqrt(G.mean(axis=1)+.1);G*=weight[:,None];X*=weight[None,:];rank=np.linalg.matrix_rank(G);assert rank==len(self.types);condition=float(np.linalg.cond(G))
  if regularization:
   lam=.01*np.sum(G*G)/G.shape[1];G=np.vstack([G,np.sqrt(lam)*np.eye(len(self.types))]);X=np.column_stack([X,np.zeros((len(X),len(self.types)))])
  co=np.array([nnls(G,x,maxiter=1000)[0] for x in X]);tot=co.sum(axis=1);frac=np.divide(co,tot[:,None],out=np.full_like(co,np.nan),where=tot[:,None]>0);err=np.linalg.norm((G@co.T).T-X,axis=1)/np.maximum(np.linalg.norm(X,axis=1),1e-12)
  return frac,dict(markers=len(markers),signature_rank=int(rank),signature_condition=condition,zero_marker_spots=int((tot<=0).sum()),median_relative_fit_error=float(np.median(err)))
