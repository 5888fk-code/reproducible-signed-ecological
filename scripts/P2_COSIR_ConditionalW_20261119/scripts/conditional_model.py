"""Fixed patient-out conditional model on original gene residuals."""
import numpy as np
from scipy.linalg import helmert
from scipy.stats import rankdata
def composition_features(frac):return np.log(frac+.01)@helmert(frac.shape[1],full=False).T
def build_features(data,niche_names,kind='primary'):
 fractions=data['fractions'] if kind=='primary' else data['fractions_'+kind];composition=composition_features(fractions);depth=np.column_stack([np.log1p(data['gene_library']),np.log1p(data['detected_genes'])]);p=np.zeros((len(depth),len(niche_names)))
 for j,name in enumerate(data['pathology_names']):p[:,niche_names.index(name)]=data['pathology_overlap'][:,j]
 return dict(depth=depth,composition_depth=np.column_stack([depth,composition]),niche_depth=np.column_stack([depth,p]),composition_niche_depth=np.column_stack([depth,composition,p]))
def fit_predict_gene_residuals(train,test,model,penalty=1.):
 X=np.vstack([x['features'][model] for x in train]);Y=np.vstack([x['R'] for x in train]);w=np.concatenate([np.repeat(1/len(x['R']),len(x['R'])) for x in train]);mu=(X*w[:,None]).sum(axis=0)/w.sum();sd=np.sqrt(((X-mu)**2*w[:,None]).sum(axis=0)/w.sum());sd=np.where(sd>1e-12,sd,1);Z=(X-mu)/sd;ym=(Y*w[:,None]).sum(axis=0)/w.sum();left=Z.T@(Z*w[:,None])+penalty*np.eye(Z.shape[1]);right=Z.T@((Y-ym)*w[:,None]);B=np.linalg.lstsq(left,right,rcond=1e-12)[0];prediction=ym+((test['features'][model]-mu)/sd)@B;return test['R']-prediction,dict(training_patient_n=len(train),feature_n=X.shape[1],penalty=penalty,training_feature_mean=mu.tolist(),training_feature_sd=sd.tolist(),gene_intercept=ym.tolist(),gene_coefficients=B.tolist())
def spearman_matrix(scores):
 ranks=rankdata(scores,axis=0);ranks-=ranks.mean(axis=0);norm=np.linalg.norm(ranks,axis=0);return (ranks.T@ranks)/(norm[:,None]*norm[None,:])
def similarity(matrix,W):
 ix=np.triu_indices(6,1);x=rankdata(matrix[ix]);y=rankdata(W[ix]);x-=x.mean();y-=y.mean();return float(x@y/(np.linalg.norm(x)*np.linalg.norm(y)))
