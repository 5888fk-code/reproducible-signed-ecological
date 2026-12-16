import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile, ZIP_DEFLATED
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
OUT = ROOT/'results'
P = ['VASCULAR','HYPOXIA','IMMUNE','ECM','NEURAL','REACTIVE']
read = lambda name: pd.read_csv(OUT/name,sep='\t')
summary = read('audit_summary.tsv').set_index('cohort')
decomp = read('same_cross_gene_decomposition.tsv').set_index('cohort')
primary = summary.loc['primary42']
decision = json.loads((OUT/'DECISION.json').read_text())
verification = read('INDEPENDENT_R_VERIFICATION.tsv')
assert (verification.status == 'PASS').all()
frozen = ROOT.parent/'GBM_Paper2_BiologicalDirections_Trajectory_MRI'
assert sha256((frozen/'02_freeze/anchored_mechanism_directions.rds').read_bytes()).hexdigest() == 'e9b1bd1a6f49348abd950c217908bd570ec46ac1a2a36e5e4494d8af8c457bd7'
assert sha256((frozen/'07_discovery_coupling_geometry/consensus_coupling_matrix.tsv').read_bytes()).hexdigest() == '32f822adaab48ce3adb5a6dc64280f606a973ab7651dfc45c7a146476cbb25e6'

# Explicitly secondary, post-outcome center-influence point estimates.
weights = pd.read_csv(ROOT/'inputs/normalized_weights.tsv',sep='\t').set_index('gene')[P]
genes = weights.index.to_numpy()
B = weights.to_numpy()
patients = pd.read_csv(ROOT/'inputs/patients.tsv',sep='\t')
x = pd.read_csv(ROOT/'inputs/gene_changes.tsv',sep='\t').set_index('patient_id').loc[patients.patient_id,genes].to_numpy()
mask = patients.primary42.to_numpy(bool)
patients = patients.loc[mask].reset_index(drop=True)
x = x[mask]
W = pd.read_csv(frozen/'07_discovery_coupling_geometry/consensus_coupling_matrix.tsv',sep='\t',index_col=0).loc[P,P].to_numpy()
np.fill_diagonal(W,0)
den = np.abs(W).sum()/2
partitions = read('gene_partitions.tsv')
half_a = partitions.loc[partitions.partition==1,'half'].eq('A').to_numpy()
ba = B*half_a[:,None]; ba /= np.abs(ba).sum(axis=0)
bb = B*(~half_a[:,None]); bb /= np.abs(bb).sum(axis=0)
loo = []
for site in sorted(patients.center.unique()):
    keep = patients.center.ne(site).to_numpy()
    xx = x[keep].copy()
    meta = patients.loc[keep].reset_index(drop=True)
    for idx in meta.groupby('center').indices.values():
        xx[idx] -= xx[idx].mean(axis=0)
    df = len(xx)-meta.center.nunique()
    sigma = xx.T@xx/df
    cc = B.T@sigma@B
    same = B.T@(np.diag(sigma)[:,None]*B)
    crosshalf = ((xx@ba).T@(xx@bb)+(xx@bb).T@(xx@ba))/(2*df)
    loo.append({'omitted_center':site,'N':len(xx),'T_total':(W*cc).sum()/(2*den),
                'T_cross_gene':(W*(cc-same)).sum()/(2*den),'T_crosshalf':(W*crosshalf).sum()/(2*den),
                'status':'Post-outcome point-estimate sensitivity, no significance test'})
pd.DataFrame(loo).to_csv(OUT/'secondary_leave_center_out.tsv',sep='\t',index=False,float_format='%.16g')

plt.rcParams.update({'font.family':'Arial','font.size':9,'axes.labelsize':9,'axes.titlesize':10,
                     'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','axes.spines.top':False,
                     'axes.spines.right':False,'axes.linewidth':.7,'savefig.facecolor':'white'})
fig, axes = plt.subplots(1,3,figsize=(11.6,3.5),gridspec_kw={'width_ratios':[1.02,1.12,1.02]},layout='constrained')
blue, teal, gray, red = '#2467B5','#008D96','#8B949C','#BD3549'
boot = read('primary42/decomposition_bootstrap.tsv')
for y, column, color in [(2,'T_total',blue),(1,'T_same_gene',gray),(0,'T_cross_gene',teal)]:
    estimate = decomp.loc['primary42',column]
    ci = np.quantile(boot[column],[.025,.975])
    axes[0].errorbar(estimate,y,xerr=[[estimate-ci[0]],[ci[1]-estimate]],fmt='o',color=color,capsize=3,markersize=5,lw=1.5)
    axes[0].text(.115,y,f'{estimate:.4f}',ha='left',va='center',fontsize=8,color=color)
axes[0].set(yticks=[0,1,2],yticklabels=['Cross-gene term','Same-gene term','Observed total'],ylim=(-.6,2.6),xlim=(-.005,.143),xlabel='Network-weighted covariance T')
axes[0].axvline(0,color='#CACDD0',lw=.8,zorder=0)
axes[0].set_title('a  Exact covariance decomposition',loc='left',fontweight='bold',pad=13)
axes[0].text(.04,.02,'95% patient-bootstrap intervals',transform=axes[0].transAxes,fontsize=8,color='#59636B')

null = read('primary42/geometry_matched_null.tsv')['T'].to_numpy()
axes[1].hist(null,bins=np.linspace(null.min(),null.max(),45),color='#A8B5C3',edgecolor='white',lw=.25)
axes[1].axvline(primary.T_total,color=red,lw=1.7)
axes[1].set(xlabel='T with reassigned gene loadings',ylabel='Reference draws',xlim=(-.005,.069))
axes[1].set_title('b  Matched geometry reference',loc='left',fontweight='bold',pad=13)
axes[1].text(.39,.91,f'Observed T = {primary.T_total:.4f}\n0 / 10,000 as large\nHolm P = 0.00030',transform=axes[1].transAxes,ha='left',va='top',fontsize=8.5,color=red)
axes[1].text(.39,.56,'Loading Gram matrix\npreserved exactly',transform=axes[1].transAxes,ha='left',va='top',fontsize=8,color='#59636B')

estimate = primary.half_original_T
ci = [primary.half_original_ci_low,primary.half_original_ci_high]
axes[2].errorbar(estimate,1,xerr=[[estimate-ci[0]],[ci[1]-estimate]],fmt='o',color=teal,capsize=3,markersize=5,lw=1.5)
split = read('primary42/crosshalf_original_half_scores_partitions.tsv')['T'].to_numpy()
axes[2].scatter(split,np.linspace(-.14,.14,len(split)),s=6,alpha=.45,color=blue,linewidths=0)
axes[2].set(yticks=[0,1],yticklabels=['100 fixed partitions','First fixed partition'],ylim=(-.55,1.6),xlim=(-.005,.117),xlabel='Disjoint-gene cross-half T')
axes[2].axvline(0,color='#CACDD0',lw=.8,zorder=0)
axes[2].set_title('c  No genes shared across halves',loc='left',fontweight='bold',pad=13)
axes[2].text(.05,.94,'100 genes per half\n100 / 100 partitions positive',transform=axes[2].transAxes,va='top',fontsize=8.5,color=teal)
axes[2].text(.05,.02,'Repeated partitions of the same 42 patients',transform=axes[2].transAxes,fontsize=8,color='#59636B')
for ax in axes:
    ax.tick_params(labelsize=8)
fig.savefig(ROOT/'ScoreStructure_Audit.png',dpi=240)
fig.savefig(ROOT/'ScoreStructure_Audit.svg')
fig.savefig(ROOT/'ScoreStructure_Audit.pdf')
plt.close(fig)

