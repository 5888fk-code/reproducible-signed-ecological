"""Exact numerical port of archived spatial preprocessing; no refitting U/F0/W."""
import numpy as np
def score(counts,f0,directions):
 x=np.asarray(counts,float);sd=x.std(axis=0,ddof=1);z=np.divide(x-x.mean(axis=0),sd,out=np.zeros_like(x),where=sd>0);z[~np.isfinite(z)]=0
 F=z@f0/np.abs(f0).sum();fc=F-F.mean();yc=z-z.mean(axis=0);ss=fc@fc
 R=yc-fc[:,None]*((fc@yc)/ss)[None,:] if ss>0 else np.zeros_like(z)
 return R@directions,F,R,z
