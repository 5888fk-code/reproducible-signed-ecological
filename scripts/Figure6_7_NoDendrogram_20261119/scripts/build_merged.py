from style import *
from cluster_order import cluster_patterns

f=Figure('6_7_Merged',185,layout_height=218)
AP=['NEURAL','REACTIVE','VASCULAR','ECM','HYPOXIA','IMMUNE']
AS=['NEU','REA','VAS','ECM','HYP','IMM']
PREV=ROOT/'Figures5_7_VisualRedesign_20261119/SourceData'
A=PREV/'Figure6';B=PREV/'Figure7'
frames=[f.read(A/p,'a',q) for p,q in [
 ('plotted_transition_values.tsv','all5discovery six-program measured paired changes'),
 ('GSE339484_all_patient_changes.tsv','all10GSE339484 measured paired changes'),
 ('GLASS_all_patient_changes.tsv','all115GLASS measured paired changes')]]
gate=f.read(A/'GSE254145_signflip_null_summary.tsv','a','negative exact discovery direction test').iloc[0]
points=f.read(A/'plotted_K_patient_points.tsv','b','all125K observations and archived categorical offsets')
metrics=f.read(A/'signed_laplacian_patient_metrics.tsv','b','all125archived patient K values')
named_metrics=f.read(MASTER/'Analysis/paper2/GBM_Paper2_BiologicalDirections_Trajectory_MRI/17_longitudinal_validation/16_geometry_constraint/signed_laplacian_patient_metrics.tsv','a','original patient-ID-linked125K/Q records; exported display IDs differ',name='original_named_patient_K_Q.tsv')
lap=f.read(A/'signed_laplacian_results.tsv','b,c','Q observations K summaries and original tests').set_index('cohort')
qh=f.read(A/'plotted_Q_histograms.tsv','c','all archived bin edges and counts for two10000draw nulls')
patients=f.read(B/'plotted_patient_heatmap_order.tsv','d','all42CARE changes in archived center/patient order')
cov=f.read(B/'plotted_covariance_matrix.tsv','e','all15unique CARE covariance pairs',0).loc[P,P]
labels=f.read(B/'no_known_GLASS_overlap_original_score_network_label_reference.tsv','e','all720conditional network-label assignments')
summary=f.read(B/'summary.tsv','f,g','all four archived CARE estimates intervals and tests')
nh=f.read(B/'plotted_T_null_histogram.tsv','g','unchanged10000draw CARE patient null histogram')
W=f.read(A/'consensus_coupling_matrix.tsv','a','unchanged frozen W; K/Q retained as descriptive columns, not ordering',0).loc[P,P]
loo=f.read(B/'leave_one_center_out.tsv','h','all deterministic center omissions')
ploo=f.read(B/'no_known_GLASS_overlap_original_score_patient_leave_one_out.tsv','h','all42patient omission estimates')
primary=summary[summary.cohort.eq('no_known_GLASS_overlap')&summary['mode'].eq('original_score')].iloc[0]
centers=['Duke University','MD  Anderson Cancer Center','NorLux','Pitié-Salpêtrière Hospital',"St.Michael's Hospital",'Tokyo University']
names=['Duke','MDACC','NorLux','Pitié','St Michael','Tokyo']
assert [len(v) for v in frames]==[5,10,115] and len(patients)==42 and len(points)==125 and len(labels)==720
assert gate.empirical_P==1 and not patients[P].isna().any().any()

# A: six-axis pattern clustering; the earlier K/Q remain descriptive source values.
ix=np.triu_indices(6,1);weights=W.to_numpy()[ix];laplacian=np.diag(np.abs(W.to_numpy()).sum(axis=0))-W.to_numpy()
verified=[]
for name,frame in zip(['GSE254145','GSE339484','GLASS'],frames):
 delta=frame[P].to_numpy();products=delta[:,ix[0]]*delta[:,ix[1]]
 frame['display_K']=(np.sign(products)*weights).sum(axis=1)/np.abs(weights).sum()
 frame['display_Q']=np.einsum('ni,ij,nj->n',delta,laplacian,delta)/np.sum(delta**2,axis=1)
 frame['K_source']='derived for display only' if name=='GSE254145' else 'verified against archived patient metrics'
 if name!='GSE254145':
  match=frame.merge(named_metrics[named_metrics.cohort.eq(name)],on='patient_id',validate='one_to_one')
  assert len(match)==len(frame) and np.allclose(match.display_K,match.K_observed,rtol=0,atol=1e-12) and np.allclose(match.display_Q,match.Q_observed,rtol=0,atol=1e-12)
  exported=metrics[metrics.cohort.eq(name)].sort_values(['Q_observed','K_observed'])
  original=match.sort_values(['Q_observed','K_observed'])
  assert np.allclose(exported[['Q_observed','K_observed']],original[['Q_observed','K_observed']],rtol=0,atol=1e-12)
  archived=named_metrics[named_metrics.cohort.eq(name)].set_index('patient_id').loc[frame.patient_id]
  frame['display_K']=archived.K_observed.to_numpy();frame['display_Q']=archived.Q_observed.to_numpy()
  verified.append(name)
f.head(4,214,'a','Six-program recurrence-change patterns')
f.text(8.5,209.7,'Within-cohort clustering · cosine distance · average linkage',6,color=MUTED)
display=[]
for x,w,name,frame in [(17,18,'GSE254145',frames[0]),(40,27,'GSE339484',frames[1]),(72,102,'GLASS',frames[2])]:
 frame=frame.sort_values('patient_id',kind='stable').copy();n=len(frame)
 order,tree,distance_matrix=cluster_patterns(frame[P].to_numpy())
 pd.DataFrame(tree,columns=['left_child','right_child','linkage_distance','members']).to_csv(f.data/f'{name}_average_cosine_linkage.tsv',sep='\t',index=False)
 pd.DataFrame(distance_matrix,index=frame.patient_id,columns=frame.patient_id).to_csv(f.data/f'{name}_cosine_distances.tsv',sep='\t',index_label='patient_id')
 frame['input_index']=np.arange(n);frame=frame.iloc[order].copy();frame['display_rank']=np.arange(1,n+1)
 values=frame[AP].to_numpy().T
 assert np.max(np.abs(values))<1.2
 ax=f.ax(x,176.5,w,25.5);mesh=ax.pcolormesh(np.arange(n+1),np.arange(7),values,cmap=CMAP,vmin=-1.2,vmax=1.2,rasterized=False)
 ax.set(xlim=(0,n),ylim=(6,0));ax.axis('off');f.text(x+w/2,204.2,name,6.2,ha='center',fontweight='bold');f.text(x+w/2,173.6,f'n = {n}',5.9,ha='center',color=MUTED)
 display.append(frame.assign(cohort=name))
for j,m in enumerate(AP):
 y=176.5+(5.5-j)*25.5/6
 f.text(14.5,y,AS[j],6,ha='right',va='center');f.fig.add_artist(Rectangle((15.2/180,(y-.45)/218),.85/180,.9/218,transform=f.fig.transFigure,color=COLORS[m],lw=0))
f.colorbar(mesh,120,171,54,'Recurrence − primary score',[-1.2,0,1.2],labelsize=5.9)
f.text(8.5,168.2,'Discovery common direction: R = 0.242; exact P = 1.000',6,color=MUTED)
pd.concat(display,ignore_index=True).to_csv(f.data/'all130displayed_changes.tsv',sep='\t',index=False)
pd.DataFrame(dict(display_row=range(1,7),program=AP,label=AS,colour=[COLORS[m] for m in AP])).to_csv(f.data/'panel_a_row_order.tsv',sep='\t',index=False)

# B: complete distributions; observed points, not simulated pseudopatients.
f.head(4,159,'b','Patient-level compatibility');f.text(8.5,154.6,'125 paired patients · median and IQR',6,color=MUTED)
ax=f.ax(14,119,54,31)
for j,name in enumerate(['GSE339484','GLASS']):
 col=COHORT[name];v=metrics.loc[metrics.cohort.eq(name),'K_observed'].to_numpy();pp=points[points.cohort.eq(name)]
 assert np.allclose(np.sort(v),np.sort(pp.K_observed))
 ax.boxplot(v,positions=[j-.26],widths=.235,whis=1.5,showfliers=False,patch_artist=True,manage_ticks=False,
  boxprops=dict(facecolor=to_rgba(col,.09),edgecolor=col,lw=.8),medianprops=dict(color=col,lw=1),whiskerprops=dict(color=col,lw=.65),capprops=dict(color=col,lw=.65))
 ax.scatter(pp.plot_x,pp.K_observed,s=8 if j==0 else 7,marker='o' if j==0 else '^',color=col,edgecolor='white',linewidth=.16,alpha=.88)
ax.axhline(0,color=MUTED,lw=.55,ls=(0,(2,2)));ax.set(xlim=(-.59,1.64),ylim=(-.5,1),xticks=[0,1],xticklabels=['GSE339484','GLASS'],yticks=[-.5,0,.5,1]);ax.set_ylabel('Edge compatibility K',fontsize=6,labelpad=2);ax.tick_params(length=1.6,pad=2,labelsize=5.8)
f.markerkey(8.5,109.7,'K > 0: 9/10',COHORT['GSE339484'],'o',size=6.25);f.markerkey(45,109.7,'95/115',COHORT['GLASS'],'^',size=6.25)

# C: common-axis null shapes. Peak scaling is explicit and fully reversible.
f.head(81,159,'c','Graph energy under label nulls');f.text(85.5,154.6,'10,000 permutations / cohort · equal peak heights',5.8,color=MUTED)
ax=f.ax(103,119,71,31)
for name,base in [('GSE339484',1),('GLASS',0)]:
 h=qh[qh.cohort.eq(name)];edges=np.r_[h.left.to_numpy(),h.right.iloc[-1]];counts=h['count'].to_numpy();assert counts.sum()==10000
 occupied=np.flatnonzero(counts);assert edges[occupied[0]]>=.4 and edges[occupied[-1]+1]<=2.2
 height=counts/counts.max()*.66;col=COHORT[name]
 ax.stairs(base+height,edges,baseline=base,fill=True,facecolor=to_rgba(col,.16),edgecolor=col,lw=.7)
 obs=float(lap.loc[name,'Q_observed_median']);ax.vlines(obs,base-.025,base+.71,color=POS,lw=1)
 ax.text(obs+.035,base+.73,f'Q = {obs:.3f}',fontsize=5.8,color=POS,va='bottom')
ax.set(xlim=(.4,2.2),ylim=(-.08,1.98),xticks=[.5,1,1.5,2],yticks=[1.25,.25],yticklabels=['GSE339484','GLASS']);ax.tick_params(axis='y',length=0,pad=3,labelsize=5.9);ax.tick_params(axis='x',length=1.6,pad=1,labelsize=5.8);ax.spines['left'].set_visible(False);ax.set_xlabel('Randomized cohort median Q',fontsize=6,labelpad=2)
f.text(85.5,108.8,'Red ticks: observed · P < 0.0001 in both cohorts',5.9,color=POS)

# D spans the two lower evidence rows: every patient remains in view.
f.head(4,100,'d','Heterogeneity beyond mean shifts');f.text(8.5,95.5,'CARE · 42 pairs · 6 centers',6,color=MUTED)
ax=f.ax(20,12,53,77);v=patients[P].to_numpy();assert np.max(np.abs(v))<=1.6
im=ax.pcolormesh(np.arange(7),np.arange(43),v,cmap=CMAP,vmin=-1.6,vmax=1.6,rasterized=False);ax.set(xlim=(0,6),ylim=(42,0));ax.axis('off')
for j,m in enumerate(P):
 x=20+(j+.5)*53/6;f.text(x,92,SHORT[j],6.1,ha='center');f.fig.add_artist(Rectangle(((x-.5)/180,90/218),1/180,.7/218,transform=f.fig.transFigure,facecolor=COLORS[m],edgecolor='none'))
start=0
for center,name in zip(centers,names):
 n=int(patients.center.eq(center).sum());assert n>0;f.text(18.5,12+(42-start-n/2)*77/42,name,6,ha='right',va='center')
 if start:ax.axhline(start,color='white',lw=.85)
 start+=n
f.colorbar(im,25,8.5,43,'Center-adjusted score change',[-1.6,0,1.6],labelsize=5.8)

# E/F derive from the same patients; W is never fitted here.
f.head(81,100,'e','Shared covariance');f.text(85.5,95.5,'Frozen labels: rank 1 / 720',5.8,color=MUTED)
ax=f.ax(90,50,39,39);v=cov.to_numpy().copy();np.fill_diagonal(v,np.nan)
im=ax.pcolormesh(np.arange(7),np.arange(7),np.ma.masked_invalid(v),cmap=CMAP,vmin=-.12,vmax=.12,rasterized=False)
ax.set(xlim=(0,6),ylim=(6,0),xticks=np.arange(6)+.5,xticklabels=SHORT,yticks=np.arange(6)+.5,yticklabels=SHORT);ax.tick_params(length=0,pad=2,labelsize=5.8)
for j,m in enumerate(P):ax.plot(j+.5,-.4,'s',color=COLORS[m],markersize=2.6,clip_on=False)
for j in range(6):
 for k in range(6):
  if j!=k:ax.text(k+.5,j+.5,f'{v[j,k]:.2f}',fontsize=6,ha='center',va='center',color=f.cellink(v[j,k],.12))
for s in ax.spines.values():s.set_visible(False)
f.colorbar(im,90,43,39,'Off-diagonal covariance',[-.12,0,.12],labelsize=5.8)

f.head(81,30,'g','Patient-null test');f.text(85.5,25.7,'T = 0.0614; P = 0.0001',5.8,color=POS)
ax=f.ax(91,7,38,15);edges=np.r_[nh.left.to_numpy(),nh.right.iloc[-1]];counts=nh['count'].to_numpy();assert counts.sum()==10000
ax.stairs(counts,edges,fill=True,facecolor=to_rgba(NEG,.13),edgecolor=NEG,lw=.65);ax.axvline(primary['T'],color=POS,lw=1)
ax.set(xlim=(edges[0],edges[-1]),ylim=(0,counts.max()*1.1),xticks=[-.02,0,.03,.06],yticks=[0,1000]);ax.tick_params(length=1.5,pad=1,labelsize=5.6);ax.set_xlabel('Network covariance T',fontsize=5.8,labelpad=2);ax.set_ylabel('Null count',fontsize=5.8,labelpad=2)

# G/H fill the right-hand evidence column instead of leaving an isolated footer.
f.head(133,100,'f','Bootstrap checks');f.text(137.5,95.5,'5,000 draws · 95% CI',5.8,color=MUTED)
ax=f.ax(150,59,24,30);bs=[]
for i,(cohort,mode,label) in enumerate([('no_known_GLASS_overlap','original_score','42'),('no_known_GLASS_overlap','unit_patient_vector','42 unit'),('all_first_recurrences','original_score','52'),('all_first_recurrences','unit_patient_vector','52 unit')]):
 row=summary[summary.cohort.eq(cohort)&summary['mode'].eq(mode)].iloc[0];draws=f.read(B/f'{cohort}_{mode}_bootstrap.tsv','f',f'all5000bootstrap draws: {label}');values=draws['T'].to_numpy();assert len(values)==5000 and np.allclose(np.quantile(values,[.025,.975]),[row.bootstrap_low,row.bootstrap_high],rtol=0,atol=1e-12)
 color=POS if i<2 else MUTED;y=3-i;parts=ax.violinplot(values,positions=[y],orientation='horizontal',widths=.72,points=180,showextrema=False,bw_method='scott')
 for body in parts['bodies']:body.set_facecolor(to_rgba(color,.13));body.set_edgecolor(color);body.set_alpha(None);body.set_linewidth(.65)
 ax.hlines(y,row.bootstrap_low,row.bootstrap_high,color=color,lw=.8);ax.scatter(row['T'],y,s=11,color=color,edgecolor='white',linewidth=.3,zorder=3)
 bs.append(dict(label=label,T=row['T'],CI95_low=row.bootstrap_low,CI95_high=row.bootstrap_high))
ax.axvline(0,color=MUTED,lw=.5,ls=(0,(2,2)));ax.set(xlim=(-.008,.161),ylim=(-.5,3.5),xticks=[0,.075,.15],xticklabels=['0','.075','.15'],yticks=[3,2,1,0],yticklabels=['42','42 unit','52','52 unit']);ax.tick_params(axis='y',length=0,pad=2,labelsize=5.8);ax.tick_params(axis='x',length=1.5,pad=1,labelsize=5.6);ax.spines['left'].set_visible(False);ax.set_xlabel('Covariance T',fontsize=5.8,labelpad=2)
f.text(137.5,48.6,'52 pairs: nested sensitivity',5.6,color=MUTED)
pd.DataFrame(bs).to_csv(f.data/'displayed_bootstrap_summaries.tsv',sep='\t',index=False)

f.head(133,40,'h','Center omissions');f.text(137.5,35.5,'Dashed: primary T',5.8,color=MUTED)
lc=loo[loo.cohort.eq('no_known_GLASS_overlap')&loo['mode'].eq('original_score')].set_index('omitted_center').loc[centers];assert len(lc)==6 and lc['T'].gt(0).all() and ploo['T'].gt(0).all()
ax=f.ax(153,9,21,22)
for j,value in enumerate(lc['T']):ax.plot([primary['T'],value],[j,j],color=NEG,lw=.75);ax.plot(value,j,'o',color=NEG,markersize=3.1,markeredgecolor='white',markeredgewidth=.3)
ax.axvline(primary['T'],color=POS,lw=.6,ls=(0,(2,2)));ax.set(xlim=(0,.1),ylim=(5.6,-.6),xticks=[0,.05,.1],yticks=range(6),yticklabels=names);ax.tick_params(axis='y',length=0,pad=2,labelsize=5.6);ax.tick_params(axis='x',length=1.5,pad=1,labelsize=5.6);ax.spines['left'].set_visible(False);ax.set_xlabel('T after omission',fontsize=5.8,labelpad=2)
f.text(137.5,44.5,'Patient omissions: 42/42 T > 0',6.25,color=INK)
f.checks=dict(measured_patients=130,patient_K=125,CARE_rows=42,centers=6,unique_covariances=15,Q_null_draws=[10000,10000],T_null_draws=10000,bootstrap_settings=4,bootstrap_draws_each=5000,center_omissions=6,patient_omissions=42,original_scoring_or_W_refit=False,new_inferential_test=False,conceptual_patient_paths=False,display_clustering='within-cohort average linkage on cosine distance; optimal leaf ordering',distance_scaling='direction-based, no centering; heatmap original values',display_trees=3,clusters_cut=0,archived_K_Q_matched_patients=125,discovery_K_Q_display_only=5)
f.checks['panel_a_display_order']=AP
f.checks['dendrogram_visible']=False
f.checks['saved_linkage_trees']=3
f.checks['display_trees']=0
f.checks['heatmap_expanded_into_former_tree_space']=True
f.finish()
