from style import *
f=Figure('6_7_Context',92);D=ROOT/'Figures5_7_VisualRedesign_20261119/SourceData/Figure6'
ts=f.read(D/'trajectory_null_summary.tsv','a','archived spatial ordering summaries');tr=f.read(D/'trajectory_null.tsv','a','all archived spatial null values')
oa=f.read(D/'A4_trajectory_order.tsv','a','external A ordering result').iloc[0];ob=f.read(D/'B3_trajectory_order.tsv','a','external OCT ordering result').iloc[0]
alignment=f.read(D/'plotted_alignment_angles.tsv','b','recorded descriptive external cosines angles and P values')
spread=ts[ts.null_type.eq('spatial_permutation_within_section')&ts.statistic.eq('spread')].iloc[0];values=tr.loc[tr.null_type.eq('spatial_permutation_within_section')&tr.spread.notna(),'spread'].to_numpy();assert len(values)==1000
f.head(4,87,'a','Spatial-ordering context');f.text(8.5,82.5,'1,000 spatial permutations',5.9,color=MUTED)
ax=f.ax(12,43,38,34);edges=np.linspace(min(0,values.min()),max(values.max(),float(spread.observed))*1.025,31);ct,_=np.histogram(values,edges)
ax.stairs(ct,edges,fill=True,facecolor=to_rgba(NEG,.13),edgecolor=NEG,lw=.65);ax.axvline(spread.observed,color=POS,lw=1)
ax.set(xlim=(edges[0],edges[-1]),ylim=(0,ct.max()*1.08),xticks=[0,2,4],yticks=[0,100,200,300,400]);ax.set_xlabel('Peak separation',fontsize=6,labelpad=2);ax.set_ylabel('Null count',fontsize=6,labelpad=2);ax.tick_params(length=1.6,pad=1,labelsize=5.8)
f.text(8.5,32.5,f'Observed {spread.observed:.3f}; P = {spread.empirical_P:.3f}',5.8,color=POS)
f.text(8.5,25,f'A: order {oa.order_consistency_with_discovery:.3f}; P = {oa.empirical_P:.3f}',5.8,color=MUTED)
f.text(8.5,19,f'OCT: {ob.order_consistency_with_discovery:.3f}; P = {ob.empirical_P:.3f}',5.8,color=MUTED)
f.text(8.5,10,'Universal ordering was not established.',5.8,color=MUTED)

f.head(59,87,'b','External direction alignment');f.text(63.5,82.5,'Descriptive: discovery gate unmet',5.8,color=MUTED)
for mid,row in zip([73,100],alignment.itertuples()):
 col=COHORT[row.cohort];start=np.array([mid-8,47.]);angle=np.arccos(row.cosine);length=17
 for tip,color in [(start+[length,0],MUTED),(start+length*np.array([row.cosine,np.sin(angle)]),col)]:
  f.fig.add_artist(FancyArrowPatch(start/[180,f.H],tip/[180,f.H],transform=f.fig.transFigure,arrowstyle='-|>',mutation_scale=6.2,linewidth=.85,color=color,shrinkA=0,shrinkB=0))
 arc=np.linspace(0,angle,35);f.fig.add_artist(plt.Line2D((start[0]+6*np.cos(arc))/180,(start[1]+6*np.sin(arc))/f.H,transform=f.fig.transFigure,color=col,lw=.5))
 f.text(mid,70,row.cohort,5.8,ha='center',fontweight='bold');f.text(mid,37,f'cos = {row.cosine:.3f}',5.9,ha='center');f.text(mid,31,f'P = {row.P:.3f}',5.8,ha='center',color=MUTED)
f.text(63.5,19,'Grey arrow: frozen descriptive direction.',5.8,color=MUTED)
f.text(63.5,10,'Arrows encode cosines, not patient routes.',5.8,color=MUTED)

f.head(118,87,'c','CARE endpoint');f.text(122.5,82.5,'Retrospective, frozen-score evaluation',5.8,color=MUTED)
for x,y,title,body in [(122,60,'42 paired patients','6 centers'),(152,60,'Frozen scores','Fixed d = 8'),(122,37,'Covariance test','Compare with fixed W'),(152,37,'Center adjustment','Remove mean shifts')]:
 f.fig.add_artist(Rectangle((x/180,y/f.H),25/180,15/f.H,transform=f.fig.transFigure,facecolor='white',edgecolor='#bac2ca',lw=.55))
 f.text(x+12.5,y+10,title,5.7,fontweight='bold',ha='center');f.text(x+12.5,y+4,body,5.6,ha='center')
for start,end in [((148,67.5),(150.5,67.5)),((164.5,58),(164.5,54)),((150.5,44.5),(148,44.5))]:
 f.fig.add_artist(FancyArrowPatch(np.array(start)/[180,f.H],np.array(end)/[180,f.H],transform=f.fig.transFigure,arrowstyle='-|>',mutation_scale=5.2,lw=.6,color=MUTED))
f.text(122.5,25,'10 known GLASS-overlap pairs excluded.',5.7,color=MUTED)
f.text(122.5,19,'Patient null: 10,000 permutations.',5.7,color=MUTED)
f.text(122.5,10,'Composition inference belongs to Figure5.',5.7,color=MUTED)
f.checks=dict(spatial_null_draws=1000,negative_results_retained=True,alignment_descriptive=True,CARE_patients=42,CARE_centers=6)
f.finish()
