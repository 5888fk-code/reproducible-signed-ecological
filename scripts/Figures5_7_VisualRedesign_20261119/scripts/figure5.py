from style import *
f=Figure(5,218);BIO=ROOT/'P2_COSIR_Biology_Exploratory_20261119/results';COMP=ROOT/'P2_COSIR_Composition_Closure_20261119/results';CW=ROOT/'P2_COSIR_ConditionalW_20261119/results'
source=f.read(BIO/'cell_origin_patient_balanced.tsv','a','all108 patient-balanced cell/program enrichment estimates')
shares=f.read(BIO/'malignant_host_capture_contributions.tsv','b','all72 patient malignant/host expression shares')
variance=f.read(COMP/'patient_variance_components.tsv','c','all18signed variance fractions and bootstrap intervals')
net=f.read(CW/'original_cohort_network_results.tsv','d','original cohort network comparisons and conditional patient intervals')
strong=f.read(CW/'strong_composition_sensitivity_network.tsv','d','all stronger composition/state sensitivity estimates')
null=f.read(CW/'matched_direction_network_results.tsv','d','matched-direction null benchmarks')
W=f.read(CW.parent/'inputs/W_frozen_reference.tsv','d','unchanged frozen discovery W',0)
allnet=pd.concat([net,strong],ignore_index=True)
a=source.pivot(index='cell_type',columns='program',values='median_log2_expression_enrichment').loc[:,P].sort_index()
b=shares.pivot(index='patient',columns='program',values='malignant_capture_expression_share').loc[:,P].sort_index()
c=variance.pivot(index='program',columns='component',values='fraction_of_total_variance').loc[P]
assert a.shape==(18,6) and b.shape==(12,6) and np.allclose(c.sum(axis=1),1)
f.head(4,214,'a','Cellular expression sources');f.text(8.5,209.5,'GBM-Space · 12 patients · author labels',6,color=MUTED)
ax=f.ax(35,166,46,40);im=ax.pcolormesh(np.arange(7),np.arange(19),np.clip(a,-3,3),cmap=CMAP,vmin=-3,vmax=3,rasterized=False)
ax.set(xlim=(0,6),ylim=(18,0),xticks=np.arange(6)+.5,xticklabels=SHORT,yticks=np.arange(18)+.5,yticklabels=a.index);ax.tick_params(length=0,pad=2,labelsize=5.8);f.swatches(ax)
for sp in ax.spines.values():sp.set_visible(False)
f.colorbar(im,39,157,38,'Median patient log2 enrichment',[-3,0,3],extend='both')

f.head(96,214,'b','Malignant and host contributions');f.text(100.5,209.5,'All patients; diamond marks the mean',6,color=MUTED)
bx=f.ax(110,170,65,35)
for j,p in enumerate(P):
 bx.hlines(j,0,1,color='#edf0f3',linewidth=2,zorder=0)
 bx.scatter(b[p],j+np.linspace(-.15,.15,12),s=10,facecolor='#c2c8d0',edgecolor='white',lw=.3,zorder=2)
 bx.plot(b[p].mean(),j,'D',color=NEG,markeredgecolor='white',markeredgewidth=.4,markersize=4.4,zorder=3)
bx.set(xlim=(0,1),ylim=(5.5,-.5),yticks=range(6),yticklabels=SHORT,xticks=[0,.5,1],xticklabels=['0','50','100']);bx.tick_params(axis='y',length=0,pad=4)
bx.spines['left'].set_visible(False);bx.set_xlabel('Malignant captured-expression share (%)',labelpad=3,fontsize=6.1)
f.text(100.5,156,'Host share = 100% − malignant share',5.8,color=MUTED)

f.head(4,145,'c','Composition and state contributions');f.text(8.5,140.7,'Patient-level variance · n = 12',6,color=MUTED)
terms=[('composition','Composition',NEG,None),('within_lineage','Within lineage',TEAL,None),('cross','Cross', '#9aa3ad','///')]
for x,(_,label,col,hatch) in zip([8.5,34.5,65],terms):f.key(x,135.5,label,col,hatch,size=5.8)
cx=f.ax(16,75,60,55)
for offset,(term,label,col,hatch) in zip([-.25,0,.25],terms):
 cx.bar(np.arange(6)+offset,c[term],.235,color=to_rgba(col,.68),edgecolor=col,linewidth=.35,hatch=hatch)
cx.axhline(0,color=MUTED,lw=.6);cx.set(ylim=(-.44,1.15),yticks=[-.25,0,.5,1],xticks=range(6),xticklabels=SHORT)
cx.set_ylabel('Signed share of total variance',fontsize=6.1,labelpad=3);cx.tick_params(axis='x',length=0,pad=3)
for j,p in enumerate(P):cx.plot(j,-.37,'s',color=COLORS[p],markersize=2.8)
f.text(8.5,67,'Composition + within lineage + cross = total',5.8,color=MUTED)
f.text(8.5,63,'Signed contributions can reinforce or offset.',5.8,color=MUTED)

f.head(84,145,'d','Frozen relations after mixture adjustment');f.text(88.5,140.7,'9-lineage adjustment · 5 patients per cohort',6,color=MUTED)
display=[];ix=np.triu_indices(6,1);wv=W.loc[P,P].to_numpy()[ix]
for x,cohort,label,marker in [(94,'A','GSE194329','s'),(141,'B','OCT','^')]:
 d=f.read(CW/f'W_{cohort}_composition_depth_OLS.tsv','d','all15conditional spatial coefficients; no edge filtering',0).loc[P,P];values=d.to_numpy()[ix]
 da=f.ax(x,103,31,31);da.plot([-1,1],[-1,1],color='#9aa3ad',lw=.6,ls=(0,(2,2)),zorder=0)
 da.scatter(wv,values,s=14,marker=marker,color=COHORT[cohort],edgecolor='white',linewidth=.35,alpha=.9)
 da.set(xlim=(-1,1),ylim=(-1,1),xticks=[-1,0,1],yticks=[-1,0,1]);da.tick_params(length=1.8,pad=1,labelsize=5.8)
 da.set_xlabel('Frozen W',labelpad=2,fontsize=6)
 if cohort=='A':da.set_ylabel('Adjusted coupling',labelpad=2,fontsize=6)
 f.text(x+15.5,136.5,label,6.2,fontweight='bold',ha='center')
 row=net[net.cohort.eq(cohort)&net.model.eq('composition_depth_OLS')].iloc[0]
 f.text(x+15.5,92.5,f'Similarity {row.similarity:.3f}; P = 0.001',5.8,ha='center',color=COHORT[cohort])
 for j,k in zip(*ix):display.append(dict(cohort=cohort,program_a=P[j],program_b=P[k],frozen_W=float(W.loc[P[j],P[k]]),conditional_W=float(d.iloc[j,k])))
pd.DataFrame(display).to_csv(f.data/'conditional_scatter_all15pairs.tsv',sep='\t',index=False)
f.text(88.5,88.2,'Short ticks below: matched-null q95 (linear)',5.5,color=MUTED)
f.text(88.5,84.8,'Across controls · network similarity (95% CI)',5.8,color=MUTED)
models=[('raw','Before adjustment'),('composition_depth_OLS','9 lineages · linear'),('composition_quadratic_depth_OLS','9 lineages · quadratic'),('state18_depth_OLS','18 cell / tumor states'),('withinpatient_state18_depth_OLS','18 states · within-patient')]
dx=f.ax(117,61,57,21);modelrows=[]
for cohort,off,marker in [('A',-.14,'s'),('B',.14,'^')]:
 for j,(model,label) in enumerate(models):
  r=allnet[allnet.cohort.eq(cohort)&allnet.model.eq(model)].iloc[0]
  dx.plot([r.CI95_low,r.CI95_high],[j+off]*2,color=COHORT[cohort],lw=.85,ls='-' if cohort=='A' else (0,(3,1.2)))
  dx.plot(r.similarity,j+off,marker=marker,markersize=3.1,markeredgewidth=.6,markerfacecolor=COHORT[cohort] if cohort=='A' else 'white',markeredgecolor=COHORT[cohort])
  modelrows.append(dict(cohort=cohort,model=model,similarity=r.similarity,CI95_low=r.CI95_low,CI95_high=r.CI95_high))
  if model=='composition_depth_OLS':
   q=float(null[null.cohort.eq(cohort)&null.model.eq(model)].null_q95.iloc[0]);dx.vlines(q,j+off-.1,j+off+.1,color=COHORT[cohort],lw=.8)
dx.set(xlim=(0,1.03),ylim=(4.6,-.6),xticks=[0,.5,1],yticks=range(5),yticklabels=[x[1] for x in models]);dx.tick_params(axis='y',length=0,pad=2,labelsize=5.6);dx.tick_params(axis='x',length=1.5,pad=1,labelsize=5.8);dx.spines['left'].set_visible(False)
pd.DataFrame(modelrows).to_csv(f.data/'network_model_estimates_all10.tsv',sep='\t',index=False)

matrices={}
for x,letter,term,label in [(15,'e','total','Observed'),(58,'f','composition','Composition'),(101,'g','within_lineage','Within lineage'),(144,'h','cross','Cross term')]:
 f.head(x-5,52,letter,label);matrix=f.read(COMP/f'regional_standardized_covariance_{term}.tsv','e-h','all15regional covariance component pairs',0).loc[P,P];matrices[term]=matrix
 vals=matrix.to_numpy().copy();np.fill_diagonal(vals,np.nan);ax=f.ax(x,18,31,31);im=ax.pcolormesh(np.arange(7),np.arange(7),np.ma.masked_invalid(vals),cmap=CMAP,vmin=-.65,vmax=.65,rasterized=False)
 ax.set(xlim=(0,6),ylim=(6,0),xticks=np.arange(6)+.5,xticklabels=SHORT,yticks=np.arange(6)+.5,yticklabels=SHORT if letter=='e' else ['']*6);ax.tick_params(length=0,pad=2,labelsize=5.8)
 for j,k in zip(*ix):ax.text(k+.5,j+.5,f'{vals[j,k]:.2f}',ha='center',va='center',fontsize=5.7,color=f.cellink(vals[j,k],.65))
 for sp in ax.spines.values():sp.set_visible(False)
f.colorbar(im,53,10,78,'Standardized regional covariance · f + g + h = e',[-.6,0,.6],labelsize=6)
error=np.max(np.abs((matrices['composition']+matrices['within_lineage']+matrices['cross']-matrices['total']).to_numpy()[~np.eye(6,dtype=bool)]));assert error<1e-12
f.checks=dict(patient_share_observations=72,variance_components=18,conditional_pairs=30,network_summaries=10,regional_pair_values=60,reconstruction_error=float(error),projection_refit=False)
f.finish()
