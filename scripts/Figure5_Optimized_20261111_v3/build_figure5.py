from pathlib import Path
from importlib.util import spec_from_file_location,module_from_spec
from hashlib import sha256
import json,shutil,subprocess
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,Normalize,to_rgb
from matplotlib.patches import Rectangle,Circle
from PIL import Image
from pypdf import PdfReader

OUT=Path(__file__).resolve().parent;ROOT=OUT.parent
PROJECT=ROOT/'GBM_Paper2_BiologicalDirections_Trajectory_MRI';COUPLING=PROJECT/'07_discovery_coupling_geometry'
spec=spec_from_file_location('figure_helpers',ROOT/'Figure3_Optimized_20261111_v2/build_figure3.py')
a=module_from_spec(spec);spec.loader.exec_module(a);plt.close(a.fig)
MECH=a.MECH;SHORT=dict(zip(MECH,['VAS','HYP','IMM','ECM','NEU','REA']))
a.WIDTH=180;a.HEIGHT=170;a.OUT=OUT
a.COLOR=json.loads((ROOT/'Figure3_4_Typography_20261111/PALETTE.json').read_text(encoding='utf-8'))
REG={};DATA=OUT/'data';DATA.mkdir(exist_ok=True)
def read(path,role,**kw):
    path=Path(path);dst=DATA/path.name
    if path.resolve()!=dst.resolve():shutil.copy2(path,dst)
    REG[dst.name]={'source':str(path),'sha256':sha256(path.read_bytes()).hexdigest(),'role':role}
    return pd.read_csv(dst,sep='\t',**kw)
matrix=read(COUPLING/'consensus_coupling_matrix.tsv','a,b frozen median-over-33-patients consensus',index_col=0).loc[MECH,MECH]
signs=read(COUPLING/'coupling_sign_consistency.tsv','c all15 original sign-consistency results')
lopo=read(COUPLING/'loo_coupling_stability.tsv','e all33 original omission runs')
loso=read(COUPLING/'leave_one_source_coupling_stability.tsv','f all4 original source omissions')
null=read(PROJECT/'13_nulls/coupling_strength_null.tsv','d all1000 archived mechanism-label permutations')
ns=read(COUPLING/'coupling_strength_null_summary.tsv','d original observed/q99/P summary').iloc[0]
patient_pairs=read(DATA/'all_33_patient_pair_coefficients.tsv','verification export of frozen33patient RDS, all495 pairs')
selection=read(ROOT/'paper2_figure_rebuild/03_data/shared/patient_matrix_selection.tsv','supplement archived seed20260915 random selection')
patient_matrices=[read(ROOT/f'paper2_figure_rebuild/03_data/shared/patient_matrix_{i:02d}.tsv',f'supplement original selected patient{i}',index_col=0).loc[MECH,MECH] for i in range(1,7)]
assert matrix.shape==(6,6) and np.allclose(matrix,matrix.T) and np.allclose(np.diag(matrix),1)
assert len(lopo)==33 and len(loso)==4 and len(signs)==15 and len(null)==1000 and len(patient_pairs)==495
assert lopo.n_sign_flips.eq(0).all() and loso.n_sign_flips.eq(0).all()
observed=float(np.abs(matrix.to_numpy()[np.triu_indices(6,1)]).mean())
assert np.isclose(observed,ns.observed) and np.isclose(np.quantile(null.null_mean_abs_consensus_coupling,.99),ns.null_q99)
assert np.isclose((1+(null.null_mean_abs_consensus_coupling>=observed).sum())/1001,ns.empirical_P)
for row in signs.itertuples():
    values=patient_pairs.loc[patient_pairs.mechanism_i.eq(row.mechanism_i)&patient_pairs.mechanism_j.eq(row.mechanism_j),'coupling']
    assert len(values)==33 and np.isclose(np.median(values),row.consensus_coupling)
    assert np.isclose(np.mean(np.sign(values)==np.sign(row.consensus_coupling)),row.sign_consistency)

POS='#b2182b';NEG='#2166ac';cmap=LinearSegmentedColormap.from_list('signed_coupling',[NEG,'#ffffff',POS],N=257);norm=Normalize(-1,1)
def reset(height):
    a.TEXT=[];a.AXES=[];a.HEIGHT=height
    a.fig=plt.figure(figsize=(180/25.4,height/25.4),dpi=300,facecolor='white')
    a.base=a.fig.add_axes([0,0,1,1]);a.base.set(xlim=(0,180),ylim=(height,0));a.base.axis('off')
def key_text(x,y,value,color,size=6.5,ha='left',weight='normal'):
    label=a.text(x,y,value,size=size,weight=weight,ha=ha)
    a.fig.canvas.draw();box=label.get_window_extent(a.fig.canvas.get_renderer());inv=a.base.transData.inverted()
    left,_=inv.transform((box.x0,box.y0));a.base.add_patch(Rectangle((left-1.65,y-.55),1.1,1.1,facecolor=color,edgecolor='none'))
    return label
def luminosity(rgb):
    rgb=np.asarray(rgb);linear=np.where(rgb<=.04045,rgb/12.92,((rgb+.055)/1.055)**2.4)
    return float(linear@np.array([.2126,.7152,.0722]))
cell_records=[]
def draw_matrix(frame,x,y,size,role,diagonal_muted=False):
    step=size/6
    for i,name in enumerate(MECH):
        a.text(x-1.5,y+(i+.5)*step,SHORT[name],ha='right',weight='bold')
        a.text(x+(i+.5)*step,y-3.3,SHORT[name],ha='center',weight='bold')
        for j,other in enumerate(MECH):
            value=float(frame.loc[name,other]);rgb=np.array(to_rgb('#eff1f3')) if diagonal_muted and i==j else np.array(cmap(norm(value))[:3])
            lum=luminosity(rgb);white=1.05/(lum+.05);black=(lum+.05)/.05
            ink='#ffffff' if white>black else '#000000'
            a.base.add_patch(Rectangle((x+j*step,y+i*step),step,step,facecolor=rgb,edgecolor='white',lw=.4))
            a.text(x+(j+.5)*step,y+(i+.5)*step,f'{value:.2f}',size=6.5,color=ink,ha='center')
            cell_records.append({'role':role,'row':name,'column':other,'value':value,'contrast':max(white,black)})
def color_bar(x,y,width):
    bar=a.axes((x,y,width,1.5));bar.imshow(np.linspace(-1,1,257)[None,:],cmap=cmap,norm=norm,aspect='auto');bar.axis('off')
    for xx,s in [(x,'−1'),(x+width/2,'0'),(x+width,'+1')]:a.text(xx,y+4.2,s,ha='center')

reset(170)
a.heading('a','Consensus coupling',3,4)
a.text(7,9.5,'Median across 33 patients',color=a.MUTED)
draw_matrix(matrix,14,23,40.5,'main',diagonal_muted=True)
color_bar(14,68.5,40.5)
a.text(34.25,78,'Consensus Spearman coupling',ha='center')
a.text(34.25,83.5,'Self-correlations muted',ha='center',color=a.MUTED)

a.heading('b','Signed network',63,4)
a.text(67,9.5,'All 15 nonredundant edges',color=a.MUTED)
cx,cy,r=86.5,47,20
units={'VASCULAR':(0,-1),'HYPOXIA':(.91,-.36),'IMMUNE':(.91,.53),'ECM':(0,1),'NEURAL':(-.91,.53),'REACTIVE':(-.91,-.36)}
positions={name:(cx+r*u,cy+r*v) for name,(u,v) in units.items()};edge_records=[]
for i,first in enumerate(MECH):
    for second in MECH[i+1:]:
        value=float(matrix.loc[first,second]);p1=positions[first];p2=positions[second]
        width=.4+2.3*abs(value);style='-' if value>0 else (0,(2,1.5));color=POS if value>0 else NEG
        a.base.plot([p1[0],p2[0]],[p1[1],p2[1]],color=color,lw=width,ls=style,alpha=.8,zorder=2)
        edge_records.append({'first':first,'second':second,'coupling':value,'line_width_pt':width,'style':'solid' if value>0 else 'dashed'})
label_positions={'VASCULAR':(86.5,20.5),'HYPOXIA':(109,34),'IMMUNE':(109,63.8),'ECM':(86.5,73.5),'NEURAL':(64,63.8),'REACTIVE':(64,34)}
for name in MECH:
    a.base.add_patch(Circle(positions[name],1.7,facecolor=a.COLOR[name],edgecolor='white',lw=.5,zorder=4))
    a.text(*label_positions[name],SHORT[name],ha='center',weight='bold')
a.text(90.8,47.0,f"{matrix.loc['VASCULAR','ECM']:+.2f}",size=6.5,weight='bold',bbox={'facecolor':'white','edgecolor':'none','pad':.25})
a.text(75.8,51.7,f"{matrix.loc['ECM','REACTIVE']:+.2f}",size=6.5,weight='bold',bbox={'facecolor':'white','edgecolor':'none','pad':.25})
a.base.plot([64,68],[80,80],color=POS,lw=1.2);a.text(69,80,'Positive')
a.base.plot([91,95],[80,80],color=NEG,lw=1.2,ls=(0,(2,1.5)));a.text(96,80,'Negative')
a.text(64,86.5,'Magnitude')
for x,value in [(81,.2),(101,.8)]:
    a.base.plot([x,x+5],[86.5,86.5],color=a.MUTED,lw=.4+2.3*value);a.text(x+6.3,86.5,f'{value:.1f}')
pd.DataFrame(edge_records).to_csv(DATA/'plotted_network_edges.tsv',sep='\t',index=False)

a.heading('c','Consistency across patients',120,4)
a.text(124,9.5,'33 patients · all 15 pairs',color=a.MUTED)
order=signs.assign(abs_coupling=signs.consensus_coupling.abs()).sort_values('abs_coupling',ascending=False,kind='stable').reset_index(drop=True)
order['label']=[SHORT[r.mechanism_i]+'–'+SHORT[r.mechanism_j] for r in order.itertuples()]
ax=a.axes((136,20,39,61.5))
highlight={frozenset(['VASCULAR','ECM']),frozenset(['ECM','REACTIVE'])}
for i,row in enumerate(order.itertuples()):
    yy=14-i;special=frozenset([row.mechanism_i,row.mechanism_j]) in highlight;color=POS if row.consensus_coupling>0 else NEG
    ax.barh(yy,row.sign_consistency,height=.58,color=a.to_rgba(color,.25 if special else .10),edgecolor=color,lw=.6)
    if special:a.TEXT.append(ax.text(row.sign_consistency-.025,yy,'33/33',ha='right',va='center',fontsize=6.5))
ax.set(xlim=(0,1),ylim=(-.6,14.6),xticks=[0,.5,1],xticklabels=['0','50','100'],yticks=range(14,-1,-1),yticklabels=order.label)
ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0,pad=2)
ax.set_xlabel('Patients matching sign (%)',fontsize=6.5,labelpad=2)
order.to_csv(DATA/'plotted_sign_consistency.tsv',sep='\t',index=False)

for i,name in enumerate(MECH):key_text(15.5+i*29.5,95, name,a.COLOR[name],ha='center',weight='bold')


a.heading('d','Coupling exceeds label null',3,104.5)
a.text(7,110,'1,000 stored permutations',color=a.MUTED)
key_text(14.7,116,'Null',NEG)
key_text(29.5,116,'Observed',POS)
ax=a.axes((13,121,35,37.5));values=null.null_mean_abs_consensus_coupling.to_numpy()
bins=np.linspace(.10,.285,48);counts,edges=np.histogram(values,bins);assert counts.sum()==1000
ax.stairs(counts,edges,fill=True,facecolor=a.to_rgba(NEG,.22),edgecolor=NEG,lw=.75)
maxy=max(counts)*1.12;ax.vlines(observed,0,maxy*.87,color=POS,lw=1.35)
ax.scatter([observed],[maxy*.87],s=26,color=POS,edgecolors='white',linewidths=.45,zorder=4)
ax.vlines(float(ns.null_q99),0,maxy*.87,color=a.MUTED,lw=.8,ls=(0,(2,1.5)))
a.TEXT.append(ax.text(.267,maxy*.96,f'Observed {observed:.3f}',ha='right',va='top',fontsize=6.5))
a.TEXT.append(ax.text(.151,maxy*.63,f'q99 = {ns.null_q99:.3f}',ha='left',va='center',fontsize=6.5))
ax.set(xlim=(.10,.285),ylim=(0,maxy),xticks=[.1,.2],yticks=np.arange(0,maxy,100 if maxy>200 else 50))
ax.set_xlabel('Mean absolute coupling',fontsize=6.5,labelpad=2)
ax.set_ylabel('Permutation count',fontsize=6.5,labelpad=1.5)
a.text(13,167,'Empirical P = 0.001',color=a.MUTED)
pd.DataFrame({'bin_left':edges[:-1],'bin_right':edges[1:],'count':counts}).to_csv(DATA/'plotted_coupling_null_histogram.tsv',sep='\t',index=False)

a.heading('e','Patient omission',63,104.5)
a.text(67,110,'33 runs · 0 sign flips',color=a.MUTED)
key_text(76,116,'Similarity',POS,ha='center')
key_text(105,116,'Max change',NEG,ha='center')
point_records=[];box_records=[]
for metric,box,color,limits,ticks,tick_labels in [
    ('consensus_spearman_similarity',(65.5,121,21,37.5),POS,(.97,1.005),[.975,.99,1],['0.975','0.990','1.000']),
    ('max_abs_diff',(93.5,121,23,37.5),NEG,(0,.045),[0,.02,.04],['0','0.02','0.04'])]:
    ax=a.axes(box);v=lopo[metric].to_numpy()
    ax.boxplot([v],positions=[0],widths=.44,vert=True,whis=(0,100),showfliers=False,patch_artist=True,
               boxprops={'facecolor':a.to_rgba(color,.12),'edgecolor':color,'linewidth':.8},
               medianprops={'color':a.INK,'linewidth':1.1},whiskerprops={'color':color,'linewidth':.8},
               capprops={'color':color,'linewidth':.8},manage_ticks=False)
    placed=[]
    for idx in np.argsort(v,kind='stable'):
        value=float(v[idx]);candidates=[0]+[offset for k in range(1,11) for offset in (k*.048,-k*.048)]
        def distance(offset,other):
            return ((offset-other[0])*box[2]/1.16)**2+((value-other[1])*box[3]/(limits[1]-limits[0]))**2
        offset=next((c for c in candidates if all(distance(c,p)>=.84**2 for p in placed)),None)
        if offset is None:offset=max(candidates,key=lambda c:min(distance(c,p) for p in placed))
        placed.append((offset,value));ax.scatter(offset,value,s=6,color=color,alpha=.65,edgecolors='white',linewidths=.2,zorder=4)
        point_records.append({'metric':metric,'run':int(idx+1),'left_out_patient':lopo.left_out_patient.iloc[idx],'value':value,'horizontal_offset':offset})
    q1,med,q3=np.quantile(v,[.25,.5,.75])
    box_records.append({'metric':metric,'n':len(v),'minimum':float(v.min()),'q1':float(q1),'median':float(med),'q3':float(q3),'maximum':float(v.max()),'whisker_rule':'observed minimum/maximum; not confidence interval'})
    ax.set(xlim=(-.58,.58),ylim=limits,xticks=[],yticks=ticks,yticklabels=tick_labels)
    if metric=='consensus_spearman_similarity':ax.axhline(1,color=a.MUTED,lw=.6,ls=(0,(2,1.5)),zorder=1)
a.text(63.5,167,'Boxes: median and IQR',color=a.MUTED)
lopo.assign(run=np.arange(1,34)).to_csv(DATA/'plotted_patient_omissions.tsv',sep='\t',index=False)
pd.DataFrame(point_records).to_csv(DATA/'plotted_patient_distribution_points.tsv',sep='\t',index=False)
pd.DataFrame(box_records).to_csv(DATA/'patient_distribution_box_statistics.tsv',sep='\t',index=False)

a.heading('f','Source omission',123,104.5)
a.text(127,110,'4 sources · 0 sign flips',color=a.MUTED)
key_text(148.5,116,'Similarity',POS,ha='center')
key_text(170.5,116,'Max change',NEG,ha='center')
source_order=['internal_discovery','GSE242352','GSE237183','GSE235672'];source_labels=['Internal','GSE242352','GSE237183','GSE235672']
z=loso.set_index('left_out_source').loc[source_order]
left=a.axes((141,121,15,37.5));right=a.axes((164,121,13,37.5));yy=np.arange(4)
left.hlines(yy,0,z.consensus_spearman_similarity,color=POS,lw=1.2,alpha=.75)
right.hlines(yy,0,z.max_abs_diff,color=NEG,lw=1.2,alpha=.75)
left.scatter(z.consensus_spearman_similarity,yy,s=25,color=POS,edgecolors='white',linewidth=.45,zorder=3)
right.scatter(z.max_abs_diff,yy,s=25,color=NEG,edgecolors='white',linewidth=.45,zorder=3)
for i,(first,second) in enumerate(zip(z.consensus_spearman_similarity,z.max_abs_diff)):
    a.TEXT.append(left.text(.53,i-.23,f'{first:.3f}',ha='center',va='center',fontsize=6.5))
    a.TEXT.append(right.text(.07,i-.23,f'{second:.3f}',ha='center',va='center',fontsize=6.5))
left.axvline(1,color=a.MUTED,lw=.6,ls=(0,(2,1.5)))
left.set(xlim=(0,1.10),ylim=(3.5,-.5),xticks=[0,1],xticklabels=['0','1.0'],yticks=yy,yticklabels=source_labels)
right.set(xlim=(0,.14),ylim=(3.5,-.5),xticks=[0,.1],xticklabels=['0','0.10'],yticks=[]);right.spines['left'].set_visible(False)
left.set_xlabel('vs. full',fontsize=6.5,labelpad=2);right.set_xlabel('Max abs. change',fontsize=6.5,labelpad=2)
z.assign(display_source=source_labels).to_csv(DATA/'plotted_source_omissions.tsv',sep='\t')

issues,count=a.layout_check();assert not issues,issues[:20]
for ext in ['pdf','svg']:a.fig.savefig(OUT/f'Figure5.{ext}')
plt.close(a.fig)
main_text_count=count

previous=ROOT/'Figure5_Optimized_20261111'
for suffix in ['pdf','svg','png','_preview.png']:
    name='Supplementary_PatientMatrices'+('_preview.png' if suffix=='_preview.png' else '.'+suffix)
    shutil.copy2(previous/name,OUT/name)
prior_cells=pd.read_csv(previous/'data/plotted_matrix_values_and_contrast.tsv',sep='\t')
cell_records.extend(prior_cells.loc[prior_cells.role.ne('main')].to_dict('records'))
pd.DataFrame(cell_records).to_csv(DATA/'plotted_matrix_values_and_contrast.tsv',sep='\t',index=False)
assert min(r['contrast'] for r in cell_records)>=4.5
supp_count=json.loads((previous/'TECHNICAL_AUDIT.json').read_text(encoding='utf-8'))['supplement_text_checked']

poppler="pdftoppm"
for stem in ['Figure5']:
    for dpi,suffix in [(600,''),(150,'_preview')]:
        subprocess.run([str(poppler),'-singlefile','-png','-r',str(dpi),str(OUT/f'{stem}.pdf'),str(OUT/f'{stem}{suffix}')],check=True,capture_output=True)
for rel,role in [('07_discovery_coupling_geometry/patient_coupling_matrices.rds','authoritative33patient coefficients'),('R/07_coupling_geometry.R','original consensus/sign/null/omission definitions')]:
    path=PROJECT/rel;REG[path.name]={'source':str(path),'sha256':sha256(path.read_bytes()).hexdigest(),'role':role}
(OUT/'DATA_REGISTRY.json').write_text(json.dumps(REG,ensure_ascii=False,indent=2),encoding='utf-8')
(OUT/'PALETTE.json').write_text(json.dumps({'mechanisms':a.COLOR,'positive_coupling':POS,'negative_coupling':NEG},indent=2),encoding='utf-8')
audit={'page_mm':[180,170],'main_panels':6,'main_fonts_pt':[6.5,7,8],'main_text_checked':main_text_count,'supplement_text_checked':supp_count,'layout_issues':[],'all_consensus_entries':36,'network_edges':15,'all_patient_pairs':495,'patient_sign_pairs':15,'independent_patients':33,'null_draws':1000,'null_observed':observed,'null_q99':float(ns.null_q99),'null_empirical_P':float(ns.empirical_P),'LOPO_records':33,'LOSO_records':4,'omission_metrics_separate':True,'no_pseudo_uncertainty_bars':True,'patient_distribution_whiskers':'observed min/max; boxes Q1/median/Q3, not CI','lower_panel_colors':{'comparison':POS,'null_or_change':NEG},'six_original_patient_matrices_retained_in_supplement':True,'minimum_matrix_text_contrast':min(r['contrast'] for r in cell_records),'png_pixels':list(Image.open(OUT/'Figure5.png').size),'status':'author review pending; prior files and Word unchanged'}
(OUT/'TECHNICAL_AUDIT.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(audit,ensure_ascii=False,indent=2))
