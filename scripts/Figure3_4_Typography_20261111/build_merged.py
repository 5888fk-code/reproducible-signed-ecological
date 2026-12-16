import os
from pathlib import Path
from importlib.util import spec_from_file_location,module_from_spec
from hashlib import sha256
import json, shutil, subprocess, re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize,LinearSegmentedColormap,to_rgb,to_hex
from matplotlib.patches import Rectangle
from scipy.spatial import cKDTree
from pypdf import PdfReader
from PIL import Image
from typography_helpers import apply_typography,embed_symbol_svg

OUT=Path(__file__).resolve().parent;ROOT=OUT.parent
S3=ROOT/'Figure3_Optimized_20261111_v2';S4=ROOT/'Figure4_CNS_Revision_20261030'
spec=spec_from_file_location('figure_helpers',S3/'build_figure3.py');a=module_from_spec(spec);spec.loader.exec_module(a)
plt.close(a.fig);a.OUT=OUT;a.WIDTH=180;a.HEIGHT=190
a.fig=plt.figure(figsize=(180/25.4,190/25.4),dpi=300,facecolor='white')
a.base=a.fig.add_axes([0,0,1,1]);a.base.set(xlim=(0,180),ylim=(190,0));a.base.axis('off')
DATA=OUT/'data';DATA.mkdir(exist_ok=True);REG={}
def read(path,role,**kw):
    path=Path(path);dest=DATA/path.name
    shutil.copy2(path,dest)
    REG[dest.name]={'source':str(path),'sha256':sha256(path.read_bytes()).hexdigest(),'role':role}
    return pd.read_csv(dest,sep='\t',**kw)
mech=a.MECH;short=['VAS','HYP','IMM','ECM','NEU','REA']
spatial=read(ROOT/'paper2_figure_rebuild/03_data/figure4/spatial_regular_selected_03.tsv','a all measured spot coordinates and frozen scores')
selection=read(ROOT/'paper2_figure_rebuild/03_data/figure4/representative_regular_section_selection.tsv','a archived representative-selection rule')
energies=read(S3/'data/embedding_all_dimensions.tsv','f 18 archived energies')
embed=read(S3/'data/matched_null_summary.tsv','c six primary matched-null tests',index_col=0)
enull=read(S3/'data/matched_null_values.tsv','c 6000 archived matched-direction values')
patients=read(S4/'data/D02_mechanism_spatial_metrics_patient.tsv','d all patient-level statistics')
boot=read(S4/'data/D07_mechanism_patient_bootstrap_summary.tsv','d frozen 95% patient-bootstrap intervals',index_col=0)
snull=read(S4/'data/D06_spatial_reproducibility_null.tsv','e 6000 archived spatial permutations')
ssummary=read(S4/'data/D05_mechanism_patient_spatial_null_summary.tsv','e original per-program spatial tests',index_col=0)
weights=read(S3/'data/all_genes_ordered_weights.tsv','supplement all201 frozen gene coefficients',index_col=0)
assert len(spatial)==4891 and spatial.barcode.nunique()==4891
assert spatial.section.nunique()==1 and spatial.section.iat[0]==os.environ['P2_SECTION_LABEL']
assert len(enull)==len(snull)==6000 and len(energies)==18 and len(weights)==201
assert len(patients)==198 and patients.patient.nunique()==33
assert patients.patient_Moran_k6.gt(0).all()
for name in mech:
    med=patients.loc[patients.mechanism.eq(name),'patient_Moran_k6'].median()
    nv=snull.loc[snull.mechanism.eq(name),'null_median_patient_Moran'].to_numpy()
    assert len(nv)==1000 and np.isclose(med,ssummary.loc[name,'observed'])
    assert np.isclose(np.quantile(nv,.99),ssummary.loc[name,'null_q99'])
    assert np.isclose((1+(nv>=med).sum())/1001,ssummary.loc[name,'empirical_P'])


reference_spots=read(ROOT/'paper2_figure_rebuild/03_data/figure4/spatial_regular_selected_01.tsv','b all reference section raw measured spots and six frozen scores')
consensus=read(ROOT/'GBM_Paper2_BiologicalDirections_Trajectory_MRI/07_discovery_coupling_geometry/consensus_coupling_matrix.tsv','b original median-over-33-patients Spearman consensus',index_col=0)
assert len(reference_spots)==2499 and reference_spots.barcode.nunique()==2499
# a: unmodified measured maps, shared orientation, extent, point radius and signed color scale.
a.heading('a','Six residual programs in one real section',3,4)
a.text(7,9.5,'GSE242352 · selected section · 4,891 spots · residual scores',color=a.MUTED)
provenance_path=ROOT/'paper2_figure_rebuild/06_output/figure4_review_v1/Figure4_review_v1_provenance.json'
prior=json.loads(provenance_path.read_text(encoding='utf-8'))
L=float(prior['common_score_limit_98pct_abs'])
REG['previous_map_scale']={'source':str(provenance_path),'sha256':sha256(provenance_path.read_bytes()).hexdigest(),'role':'same shared raw-score limits as original approved Figure4'}
norm=Normalize(-L,L);cmap=LinearSegmentedColormap.from_list('signed_score',['#2166ac','#f7f7f7','#b2182b'])
xy=spatial[['x','y']].to_numpy();xmin,ymin=xy.min(axis=0);xmax,ymax=xy.max(axis=0)
nn=cKDTree(xy).query(xy,k=2)[0][:,1];scale=min(25.5/(xmax-xmin),25.5/(ymax-ymin));radius=.43*np.median(nn)*scale
clipping={}
for i,name in enumerate(mech):
    x=3+i*29.5;y=18
    a.text(x+12.75,y-3.1,name,size=6.5,color=a.COLOR[name],weight='bold',ha='center')
    mid=to_hex(.78*np.ones(3)+.22*np.array(to_rgb(a.COLOR[name])))
    cmap=LinearSegmentedColormap.from_list('score_'+name,[(0,'#b7c4d4'),(.5,'#ffffff'),(1,a.COLOR[name])],N=257)
    ax=a.axes((x,y,25.5,25.5));ax.axis('off')
    ax.scatter(spatial.x,spatial.y,c=spatial[name],cmap=cmap,norm=norm,s=(radius*2*72/25.4)**2,edgecolors='none',rasterized=False)
    ax.set(xlim=(xmin-(xmax-xmin)*.025,xmax+(xmax-xmin)*.025),ylim=(ymax+(ymax-ymin)*.025,ymin-(ymax-ymin)*.025));ax.set_aspect('equal')
    clipping[name]={'below':int((spatial[name]<-L).sum()),'above':int((spatial[name]>L).sum())}
    bar=a.axes((x+2.5,y+27,20.5,1.1));bar.imshow(np.linspace(-L,L,256)[None,:],cmap=cmap,norm=norm,aspect='auto');bar.axis('off')
    for bx,value in [(x+2.5,f'−{L:.2f}'),(x+12.75,'0'),(x+23,f'+{L:.2f}')]:
        a.text(bx,y+31.2,value,size=6.5,ha='center')


# b: positive-score bivariate overlays, no winner-take-all assignment.
a.heading('b','Spatial relationships between coupled programs',3,56)
paired_records=[]
low=np.array(to_rgb('#f6f7f8'))
JOINT=np.array(to_rgb('#c23883'))
def joint_rgb(u,v,first,second):
    ca=np.array(to_rgb(a.COLOR[first]));cb=np.array(to_rgb(a.COLOR[second]))
    u=np.asarray(u)[...,None];v=np.asarray(v)[...,None]
    shared=np.minimum(u,v)
    return (1-np.maximum(u,v))*low+(u-shared)*ca+(v-shared)*cb+shared*JOINT
for pair_index,(first,second,base_x) in enumerate([('VASCULAR','ECM',3),('ECM','REACTIVE',94)]):
    coupling=float(consensus.loc[first,second])
    title=f'{short[mech.index(first)]}–{short[mech.index(second)]} · consensus ρ = {coupling:+.3f}'
    a.text(base_x+4,62.3,title,size=6.5,weight='bold')
    for j,frame in enumerate([reference_spots,spatial]):
        x=base_x+2+j*32;y=74
        a.text(x+15,67.4,frame.patient.iat[0],size=6.5,ha='center',weight='bold')
        a.text(x+15,70.6,frame.cohort.iat[0],size=6.5,ha='center',color=a.MUTED)
        xy_pair=frame[['x','y']].to_numpy();lower=xy_pair.min(axis=0);upper=xy_pair.max(axis=0);span=upper-lower
        nearest=cKDTree(xy_pair).query(xy_pair,k=2)[0][:,1];pair_scale=min(30/span);pair_radius=.43*np.median(nearest)*pair_scale
        u=np.clip(frame[first].to_numpy(),0,L)/L;v=np.clip(frame[second].to_numpy(),0,L)/L
        colors=joint_rgb(u,v,first,second)
        ax=a.axes((x,y,30,30));ax.axis('off')
        ax.scatter(frame.x,frame.y,c=colors,s=(pair_radius*2*72/25.4)**2,edgecolors='none',rasterized=False)
        ax.set(xlim=(lower[0]-.025*span[0],upper[0]+.025*span[0]),ylim=(upper[1]+.025*span[1],lower[1]-.025*span[1]));ax.set_aspect('equal')
        for k,r in enumerate(frame.itertuples()):
            paired_records.append({'pair':first+'–'+second,'patient':r.patient,'section':r.section,'barcode':r.barcode,'x':r.x,'y':r.y,'first_score':getattr(r,first),'second_score':getattr(r,second),'positive_u':u[k],'positive_v':v[k],'r':colors[k,0],'g':colors[k,1],'b':colors[k,2]})
    lx=77+pair_index*91
    key=a.axes((lx,82,9,12));q=np.linspace(0,1,65);uu,vv=np.meshgrid(q,q)
    key.imshow(joint_rgb(uu,vv,first,second),origin='lower',extent=[0,L,0,L],aspect='auto')
    key.spines[['top','right']].set_visible(True)
    for spine in key.spines.values():spine.set_color('#c9cfd6');spine.set_linewidth(.4)
    key.set(xticks=[0,L],xticklabels=['0',f'{L:.2f}'],yticks=[0,L],yticklabels=['0',f'{L:.2f}'])
    key.tick_params(labelsize=6.5,length=1.1,pad=1)
    key.set_xlabel(short[mech.index(first)],fontsize=6.5,labelpad=.7,color=a.COLOR[first])
    key.set_ylabel(short[mech.index(second)],fontsize=6.5,labelpad=.5,color=a.COLOR[second])
    a.text(lx+4.5,78.4,'Score +',size=6.5,ha='center',color=a.MUTED)
    a.text(lx+4.5,108,'Joint +',size=6.5,ha='center',color='#c23883',weight='bold')
pd.DataFrame(paired_records).to_csv(DATA/'paired_map_plotted_scores.tsv',sep='\t',index=False)

# b: frozen matched-direction null, visually distinct from the spatial null below.
a.heading('c','Biological embedding',3,115.5)
a.text(7,121,'1,000 matched directions',size=6.5,color=a.MUTED)
a.text(7,187,'P = 0.001 for each program',size=6.5,color=a.MUTED)
ax=a.axes((12,129,40,48));bins=np.linspace(0,.25,51);centers=(bins[1:]+bins[:-1])/2
for i,name in enumerate(mech):
    vals=enull.loc[enull.program.eq(name),'E'].to_numpy();n,_=np.histogram(vals,bins);h=n/n.max()*.29;y=5-i
    ax.fill_between(centers,y-h,y+h,step='mid',facecolor=a.to_rgba(a.COLOR[name],.18),edgecolor=a.COLOR[name],lw=.65)
    q=float(embed.loc[name,'null_q99']);obs=float(embed.loc[name,'E_observed'])
    ax.hlines(y,q,obs,color=a.COLOR[name],lw=.6,alpha=.55);ax.vlines(q,y-.29,y+.29,color=a.MUTED,ls=(0,(2,1.5)),lw=.7)
    ax.scatter(obs,y,s=17,color=a.COLOR[name],edgecolors='white',linewidths=.45,zorder=3)
    a.TEXT.append(ax.text(obs+.018,y,f'{obs:.3f}',fontsize=6.5,va='center'))
ax.set(xlim=(0,.77),ylim=(-.58,5.58),xticks=[0,.2,.4,.6],yticks=range(5,-1,-1),yticklabels=short)
ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0,pad=3)
for t,name in zip(ax.get_yticklabels(),mech):t.set_color(a.COLOR[name]);t.set_fontweight('bold')
ax.set_xlabel('Embedding energy E',fontsize=6.5,labelpad=2)

# c: every independent patient retained; displacement along the category axis only.
a.heading('d','Patient spatial structure',58,115.5)
a.text(62,121,'33 patients · median, 95% CI',size=6.5,color=a.MUTED)
ax=a.axes((65,129,35,48));plotted=[]
for i,name in enumerate(mech):
    group=patients.loc[patients.mechanism.eq(name)].sort_values(['patient_Moran_k6','patient'])
    placed=[]
    for row in group.itertuples():
        v=row.patient_Moran_k6;candidates=[0]+[d for k in range(1,5) for d in (k*.065,-k*.065)]
        offset=next((d for d in candidates if all(((d-d0)*(35/6.1))**2+((v-v0)*48/.95)**2>=.55**2 for d0,v0 in placed)),None)
        if offset is None:offset=max(candidates,key=lambda d:min(((d-d0)*(35/6.1))**2+((v-v0)*48/.95)**2 for d0,v0 in placed))
        placed.append((offset,v));ax.scatter(i+offset,v,s=4.5,color=a.COLOR[name],alpha=.60,edgecolors='none',zorder=2)
        plotted.append({'program':name,'patient':row.patient,'Moran_I':v,'category_offset':offset})
    med=group.patient_Moran_k6.median();lo,hi=boot.loc[name,['boot_q025','boot_q975']].astype(float)
    ax.errorbar(i,med,yerr=np.array([[med-lo],[hi-med]]),fmt='o',ms=3.7,mfc='white',mec=a.COLOR[name],mew=1,ecolor=a.INK,elinewidth=.7,capsize=2,zorder=4)
ax.set(xlim=(-.55,5.55),ylim=(0,.95),xticks=range(6),xticklabels=short,yticks=[0,.25,.5,.75])
for t,name in zip(ax.get_xticklabels(),mech):t.set_color(a.COLOR[name]);t.set_fontweight('bold')
ax.set_ylabel("Moran's I",fontsize=6.5,labelpad=1.5)
a.text(65,187,'33/33 positive per program',size=6.5,color=a.MUTED)
pd.DataFrame(plotted).to_csv(DATA/'plotted_patient_values.tsv',sep='\t',index=False)

# d: exact original spatial tests; axis break separates genuine null magnification and observation.
a.heading('e','Spatial permutation test',103,115.5)
a.text(107,121,'1,000/program',size=6.5,color=a.MUTED)
a.text(119,125.2,'Null (zoom)',size=6.5,ha='center',color=a.MUTED)
a.text(134,125.2,'Observed',size=6.5,ha='center',color=a.MUTED)
null_extent=float(np.ceil(snull.null_median_patient_Moran.abs().max()*1000)/1000)
left=a.axes((114,131,10,46));right=a.axes((128,131,11,46));hist_bins=np.linspace(-null_extent,null_extent,46);cc=(hist_bins[1:]+hist_bins[:-1])/2
assert snull.null_median_patient_Moran.between(-null_extent,null_extent).all()
for i,name in enumerate(mech):
    vals=snull.loc[snull.mechanism.eq(name),'null_median_patient_Moran'].to_numpy();n,_=np.histogram(vals,hist_bins);h=n/n.max()*.29;y=5-i
    left.fill_between(cc,y-h,y+h,step='mid',facecolor=a.to_rgba(a.COLOR[name],.18),edgecolor=a.COLOR[name],lw=.55)
    q=float(ssummary.loc[name,'null_q99']);left.vlines(q,y-.29,y+.29,color=a.MUTED,ls=(0,(2,1.5)),lw=.65)
    right.scatter(float(ssummary.loc[name,'observed']),y,s=20,color=a.COLOR[name],marker=a.MARKERS[i],edgecolors='white',linewidths=.4)
left.set(xlim=(-null_extent,null_extent),ylim=(-.58,5.58),xticks=[-null_extent,0,null_extent],xticklabels=[f'−{null_extent:.3f}','0',f'{null_extent:.3f}'],yticks=range(5,-1,-1),yticklabels=short)
left.spines['left'].set_visible(False);left.tick_params(axis='y',length=0,pad=2)
for t,name in zip(left.get_yticklabels(),mech):t.set_color(a.COLOR[name])
right.set(xlim=(.25,.60),ylim=(-.58,5.58),xticks=[.3,.5],yticks=[]);right.spines['left'].set_visible(False)
for axis,x in [(left,1),(right,0)]:
    axis.plot([x-.028,x+.028],[-.012,.012],transform=axis.transAxes,color=a.MUTED,lw=.65,clip_on=False)
a.text(123.5,183.5,"Median Moran's I",size=6.5,ha='center')
a.text(123.5,187,'P = 0.001 each',size=6.5,ha='center',color=a.MUTED)

# e: archived dimensional sensitivity, no claim of additional null calibration.
a.heading('f','Dimension sensitivity',143,115.5)
a.text(147,121,'Primary d = 8',size=6.5,color=a.MUTED)
ax=a.axes((151,129,26,48));ax.axvspan(7.91,8.09,color='#edf3f8');ends=[]
for name,marker,style in zip(mech,a.MARKERS,a.STYLES):
    z=energies.loc[energies.mechanism.eq(name)].sort_values('d');ax.plot(z.d,z.E_observed,color=a.COLOR[name],marker=marker,ls=style,lw=.85,ms=3.4,mec='white',mew=.35)
    ends.append((z.E_observed.iloc[-1],name))
previous=-np.inf
for value,name in sorted(ends):
    label_y=max(value,previous+.079);previous=label_y
    ax.plot([9.04,9.20],[value,label_y],color=a.COLOR[name],lw=.5)
    a.TEXT.append(ax.text(9.25,label_y,short[mech.index(name)],fontsize=6.5,va='center',color=a.COLOR[name]))
ax.set(xlim=(6.86,10.1),ylim=(0,.80),xticks=[7,8,9],yticks=[0,.3,.6]);ax.set_xlabel('Residual dimension d',fontsize=6.5,labelpad=2);ax.set_ylabel('Energy E',fontsize=6.5,labelpad=1)

apply_typography(a,OUT)
issues,count=a.layout_check();assert not issues,issues[:15]
for ext in ['pdf','svg']:a.fig.savefig(OUT/f'Figure3_4_Merged.{ext}')
embed_symbol_svg(OUT/'Figure3_4_Merged.svg',OUT)
plt.close(a.fig)

# Retain the full gene supplement byte-for-byte from the prior merged revision.
previous=ROOT/'Figure3_4_Merged_20261111'
for suffix in ['pdf','svg','png','_preview.png']:
    name='Supplementary_FullGeneWeights'+('_preview.png' if suffix=='_preview.png' else '.'+suffix)
    shutil.copy2(previous/name,OUT/name)
previous_audit=json.loads((previous/'TECHNICAL_AUDIT.json').read_text(encoding='utf-8'))
supp_issues=previous_audit['supplement_layout_issues'];supp_count=previous_audit['supplement_text_checked']
poppler="pdftoppm"
for stem in ['Figure3_4_Merged']:
    for dpi,suffix in [(600,''),(150,'_preview')]:
        subprocess.run([str(poppler),'-singlefile','-png','-r',str(dpi),str(OUT/f'{stem}.pdf'),str(OUT/f'{stem}{suffix}')],check=True,capture_output=True)
assert Image.open(OUT/'Figure3_4_Merged.png').size==(4252,4489)
supptext=PdfReader(OUT/'Supplementary_FullGeneWeights.pdf').pages[0].extract_text()
assert all(re.search(r'(?<![A-Za-z0-9])'+re.escape(g)+r'(?![A-Za-z0-9])',supptext) for g in weights.index)
frozen=ROOT/'GBM_Paper2_BiologicalDirections_Trajectory_MRI/06_discovery_spatial_reproducibility/discovery_mechanism_scores.rds'
REG['frozen_score_RDS']={'source':str(frozen),'sha256':sha256(frozen.read_bytes()).hexdigest(),'role':'authoritative source of actual spatial maps; verified by verify_map.R'}
REG['frozen_direction_RDS']={'source':str(ROOT/'GBM_Paper2_BiologicalDirections_Trajectory_MRI/02_freeze/anchored_mechanism_directions.rds'),'role':'full coefficient provenance inherited from verified Figure3 export'}
(OUT/'DATA_REGISTRY.json').write_text(json.dumps(REG,ensure_ascii=False,indent=2),encoding='utf-8')
(OUT/'PALETTE.json').write_text(json.dumps(a.COLOR,indent=2),encoding='utf-8')
audit={'page_mm':[180,190],'main_panels':6,'paired_spatial_maps':4,'paired_map_points':len(paired_records),'paired_display':'continuous shared/exclusive positive-component color key; magenta=joint positive component; not local correlation','paired_joint_color':'#c23883','stat_plot_height_mm':48,'real_spatial_maps':6,'spots_per_map':4891,'no_generated_maps':True,'spatial_limit':L,'spatial_color_clipping':clipping,'spatial_palette':'common pale cool-neutral negative endpoint; pure-white zero; exact program-color positive endpoint; unchanged common signed norm','patient_points':198,'independent_patients':33,'matched_direction_draws':6000,'spatial_permutation_draws':6000,'spatial_tests':'six original program-specific cohort-median tests, no pooled global test','dimension_energies':18,'main_text_checked':count,'layout_issues':issues,'gene_supplement_genes':201,'gene_supplement_coefficients':1206,'supplement_text_checked':supp_count,'supplement_layout_issues':supp_issues,'upper_label_pt':[6.5,7],'panel_letter_pt':8,'status':'author review pending; original figures and Word preserved'}
(OUT/'TECHNICAL_AUDIT.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(audit,ensure_ascii=False,indent=2))
