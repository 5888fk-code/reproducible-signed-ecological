from pathlib import Path
from hashlib import sha256
import json, shutil, subprocess
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgba, to_rgb
from matplotlib.patches import Rectangle
from matplotlib.text import Text
from pypdf import PdfReader
from PIL import Image

OUT=Path(__file__).resolve().parent; ROOT=OUT.parent
PROJECT=ROOT/'GBM_Paper2_BiologicalDirections_Trajectory_MRI'
DATA=OUT/'data'; DATA.mkdir(exist_ok=True)
M=['VASCULAR','HYPOXIA','IMMUNE','ECM','NEURAL','REACTIVE']
SHORT=['VAS','HYP','IMM','ECM','NEU','REA']
PALETTE=json.loads((ROOT/'Figure5_Optimized_20261111_v3/PALETTE.json').read_text(encoding='utf-8'))
COLOR=PALETTE['mechanisms']; POS=PALETTE['positive_coupling']; NEG=PALETTE['negative_coupling']
INK='#14171b'; MUTED='#56616d'; LIGHT='#e5e9ed'; W,H=180,210
REG={}; TEXT=[]; AXES=[]
protected={p.name:sha256(p.read_bytes()).hexdigest() for p in (ROOT/'prior_figures').glob('Figure6.*')}

def read(path,role,**kw):
    path=Path(path); dst=DATA/path.name
    shutil.copy2(path,dst)
    REG[dst.name]={'source':str(path),'sha256':sha256(path.read_bytes()).hexdigest(),'role':role}
    return pd.read_csv(dst,sep='\t',**kw)

disc=read(PROJECT/'07_discovery_coupling_geometry/consensus_coupling_matrix.tsv','b,d discovery frozen median-over-patients matrix',index_col=0).loc[M,M]
A=read(ROOT/'paper2_figure_rebuild/03_data/shared/validation_matrix_GSE194329.tsv','b,d validation A frozen consensus; verified against original RDS',index_col=0).loc[M,M]
B=read(ROOT/'paper2_figure_rebuild/03_data/shared/validation_matrix_GSE318562_OCT.tsv','b,d OCT frozen consensus; verified against original RDS',index_col=0).loc[M,M]
nullA=read(PROJECT/'09_validation_A_GSE194329/A3_coupling_similarity_null.tsv','d,e original validation A null summary').iloc[0]
nullB=read(PROJECT/'10_validation_B_GSE318562/B2_coupling_similarity_null.tsv','d,e original OCT null summary; no raw-null density inferred').iloc[0]
ffpe_sim=float(read(PROJECT/'10_validation_B_GSE318562/FFPE_coupling_similarity.tsv','f original FFPE consensus similarity').iloc[0,0])
cov=read(PROJECT/'10_validation_B_GSE318562/FFPE_coverage.tsv','f original section gene coverage')
ffpe_sec=read(PROJECT/'10_validation_B_GSE318562/FFPE_spatial_metrics_section.tsv','f section measurements used by original patient-first rule')
ffpe_stored=read(PROJECT/'10_validation_B_GSE318562/FFPE_spatial_reproducibility_summary.tsv','f original patient-first frozen summary').set_index('mechanism')
ffpe=ffpe_sec.groupby(['patient_id','mechanism'],sort=True).Moran_k6.mean().reset_index(name='Moran')
assert ffpe.patient_id.nunique()==4 and len(ffpe)==24
assert np.allclose(ffpe.groupby('mechanism').Moran.median().reindex(M),ffpe_stored.loc[M,'median_patient_Moran'])
assert cov.n_genes_common.eq(195).all() and np.allclose(cov.coverage_frac,195/201)
patient_frames=[]
for cohort,path,idcol,valcol,n in [
    ('Discovery',PROJECT/'06_discovery_spatial_reproducibility/mechanism_spatial_metrics_patient.tsv','patient','patient_Moran_k6',33),
    ('GSE194329',PROJECT/'09_validation_A_GSE194329/A2_spatial_metrics_patient.tsv','patient_id','patient_Moran',5),
    ('OCT',PROJECT/'10_validation_B_GSE318562/B4_spatial_metrics_patient.tsv','patient_id','patient_Moran',5)]:
    frame=read(path,'c frozen patient Moran values').rename(columns={idcol:'patient_id',valcol:'Moran'})[['patient_id','mechanism','Moran']]
    assert frame.patient_id.nunique()==n and len(frame)==n*6
    frame['cohort']=cohort; patient_frames.append(frame)
patients=pd.concat(patient_frames,ignore_index=True)
patients.to_csv(DATA/'plotted_primary_patient_Moran.tsv',sep='\t',index=False)
ffpe.to_csv(DATA/'plotted_FFPE_patient_Moran.tsv',sep='\t',index=False)
upper=np.triu_indices(6,1); dv=disc.to_numpy()[upper]
edges=[]
for label,mat,summary in [('GSE194329',A,nullA),('GSE318562 OCT',B,nullB)]:
    assert np.allclose(mat,mat.T) and np.allclose(np.diag(mat),1)
    similarity=float(spearmanr(dv,mat.to_numpy()[upper]).statistic)
    assert np.isclose(similarity,summary.similarity_observed)
    for i,j in zip(*upper):edges.append({'cohort':label,'mechanism_i':M[i],'mechanism_j':M[j],'discovery':disc.iloc[i,j],'validation':mat.iloc[i,j]})
pd.DataFrame(edges).to_csv(DATA/'plotted_all15_edge_comparisons.tsv',sep='\t',index=False)
pd.DataFrame([dict(cohort='GSE194329',**nullA.to_dict()),dict(cohort='GSE318562 OCT',**nullB.to_dict())]).to_csv(DATA/'plotted_frozen_null_summary.tsv',sep='\t',index=False)

plt.rcParams.update({'font.family':'Arial','font.size':6.5,'axes.labelsize':6.5,'xtick.labelsize':6.5,'ytick.labelsize':6.5,'pdf.fonttype':42,'svg.fonttype':'none','axes.unicode_minus':False,'path.simplify':False,'savefig.facecolor':'white'})
fig=plt.figure(figsize=(W/25.4,H/25.4),dpi=300,facecolor='white')
base=fig.add_axes([0,0,1,1]); base.set(xlim=(0,W),ylim=(H,0)); base.axis('off')
def text(x,y,s,size=6.5,ha='left',color=INK,weight='normal',**kw):
    artist=base.text(x,y,s,fontsize=size,ha=ha,va='center',color=color,fontweight=weight,**kw); TEXT.append(artist); return artist
def heading(letter,title,x,y):
    text(x,y,letter,8,weight='bold'); text(x+4,y,title,7,weight='bold')
def axes(x,y,w,h):
    ax=fig.add_axes([x/W,1-(y+h)/H,w/W,h/H]); AXES.append(ax)
    ax.spines[['top','right']].set_visible(False)
    for side in ['left','bottom']:ax.spines[side].set_color(MUTED);ax.spines[side].set_linewidth(.55)
    ax.tick_params(length=2.2,width=.55,pad=2,color=MUTED,labelcolor=INK)
    return ax
def key(x,y,label,color,ha='left',weight='normal'):
    t=text(x,y,label,ha=ha,weight=weight)
    fig.canvas.draw(); bb=t.get_window_extent(fig.canvas.get_renderer());left=base.transData.inverted().transform((bb.x0,bb.y0))[0]
    base.add_patch(Rectangle((left-1.8,y-.55),1.1,1.1,facecolor=color,edgecolor='none'));return t

# a: author-selected complete version; only the workflow is redrawn.
heading('a','Sequential validation without refitting',3,4)
from matplotlib.patches import FancyBboxPatch
nodes=[
    (4.5,38.5,'Discovery','Frozen d = 8','33 patients · 41 sections','Discovery'),
    (49.5,38.5,'Validation A','GSE194329','5 patients · 6 sections','GSE194329'),
    (94.5,38.5,'Primary validation B','GSE318562 · OCT','5 patients · 13 sections','GSE318562 OCT'),
    (139.5,38.0,'FFPE sensitivity','GSE318562 · FFPE','4 patients · 9 sections','GSE318562 FFPE')]
for left,width,title,ds,count,asset_name in nodes:
    sensitivity=asset_name.endswith('FFPE')
    base.add_patch(FancyBboxPatch((left,8),width,16,boxstyle='round,pad=0,rounding_size=1.2',facecolor='white',edgecolor='#aebbc5',linewidth=.6,linestyle=(0,(2,1.5)) if sensitivity else '-',zorder=1))
    text(left+width/2,11,title,weight='bold',ha='center')
    text(left+width/2,16,ds,ha='center')
    text(left+width/2,21,count,color=MUTED,ha='center')
for i in range(3):
    left=nodes[i][0]+nodes[i][1]+.5;right=nodes[i+1][0]-.5
    base.annotate('',xy=(right,16),xytext=(left,16),arrowprops={'arrowstyle':'-|>','color':MUTED,'lw':.9,'mutation_scale':6.5,'linestyle':(0,(2,1.5)) if i==2 else '-'},zorder=4)
(OUT/'WORKFLOW_ASSETS.json').write_text('[]',encoding='utf-8')

# b: primary visual anchor, identical numerical scale and order.
heading('b','Coupling geometry transfers across independent spatial cohorts',3,28)
cmap=LinearSegmentedColormap.from_list('signed_coupling',[NEG,'#ffffff',POS],N=257); norm=Normalize(-1,1)
cell_records=[]
for x,title,mat in [(12,'Discovery',disc),(69,'GSE194329',A),(126,'GSE318562 · OCT',B)]:
    size=34.; step=size/6
    text(x+size/2,35,title,ha='center',weight='bold')
    for i,m in enumerate(M):
        text(x-1.3,45+(i+.5)*step,SHORT[i],ha='right')
        text(x+(i+.5)*step,41,SHORT[i],ha='center')
        base.add_patch(Rectangle((x+(i+.5)*step-.55,42.7),1.1,.75,facecolor=COLOR[m],edgecolor='none'))
        for j,n in enumerate(M):
            value=float(mat.loc[m,n]); rgb=np.array(to_rgb('#eff1f3') if i==j else cmap(norm(value))[:3])
            linear=np.where(rgb<=.04045,rgb/12.92,((rgb+.055)/1.055)**2.4);lum=float(linear@np.array([.2126,.7152,.0722]));contrast_black=(lum+.05)/.05;contrast_white=1.05/(lum+.05)
            ink='#ffffff' if contrast_white>contrast_black else '#000000'
            base.add_patch(Rectangle((x+j*step,45+i*step),step,step,facecolor=rgb,edgecolor='white',lw=.4))
            text(x+(j+.5)*step,45+(i+.5)*step,f'{value:.2f}',ha='center',color=ink)
            cell_records.append({'cohort':title,'mechanism_i':m,'mechanism_j':n,'coupling':value,'contrast':max(contrast_black,contrast_white),'diagonal_muted':i==j})
cbar=axes(166,45,1.7,34)
for v in np.linspace(-1,1,257,endpoint=False):cbar.add_patch(Rectangle((0,v),1,2/257,facecolor=cmap(norm(v+1/257)),edgecolor='none'))
cbar.set(xlim=(0,1),ylim=(-1,1),xticks=[],yticks=[-1,0,1],yticklabels=['−1','0','+1']);cbar.yaxis.tick_right();cbar.spines[:].set_visible(False);cbar.tick_params(length=0)
text(7,83.5,'Consensus Spearman coupling; self-correlations muted',color=MUTED)
for x,m in zip([5,35,65,94,120,151],M):key(x,89,m,COLOR[m])
pd.DataFrame(cell_records).to_csv(DATA/'plotted_matrix_values.tsv',sep='\t',index=False)

from scipy.stats import gaussian_kde
DENSITY_RECORDS=[];VIOLIN_SUMMARIES=[]
def violin(ax,values,center,width,mechanism,cohort,panel):
    values=np.asarray(values,dtype=float);assert np.isfinite(values).all() and len(np.unique(values))>1
    yy=np.linspace(values.min(),values.max(),160)
    kde=gaussian_kde(values,bw_method='scott');density=kde(yy);half=density/density.max()*width/2
    envelope=ax.fill_betweenx(yy,center-half,center+half,facecolor=to_rgba(COLOR[mechanism],.15),edgecolor=COLOR[mechanism],linewidth=.55,zorder=1)
    envelope.set_gid(f'violin_{panel}_{cohort}_{mechanism}')
    VIOLIN_SUMMARIES.append({'panel':panel,'cohort':cohort,'mechanism':mechanism,'n':len(values),'minimum':float(values.min()),'maximum':float(values.max()),'median':float(np.median(values)),'Scott_factor':float(kde.factor),'max_width_category_units':width,'clipping':'observed minimum/maximum'})
    for y,den,h in zip(yy,density,half):DENSITY_RECORDS.append({'panel':panel,'cohort':cohort,'mechanism':mechanism,'Moran_grid':float(y),'KDE_density':float(den),'display_left':float(center-h),'display_right':float(center+h)})

# c: empirical patient values with descriptive violin envelopes.
heading('c','Spatial organization across patients',3,98)
text(7,103.5,'Patient values, violin densities and medians',color=MUTED)
for x,marker,label in [(9,'o','Discovery (33)'),(39,'s','A (5)'),(59,'^','OCT (5)')]:
    base.scatter([x],[109],marker=marker,s=12,facecolors='white',edgecolors=INK,linewidths=.6);text(x+2,109,label)
ax=axes(12,115,65.5,31)
point_records=[]
for k,m in enumerate(M):
    for cohort,offset,marker,size in [('Discovery',-.27,'o',5),('GSE194329',0,'s',11),('OCT',.27,'^',12)]:
        z=patients.loc[(patients.mechanism==m)&(patients.cohort==cohort)].sort_values(['Moran','patient_id'],kind='stable')
        violin(ax,z.Moran.to_numpy(),k+offset,.25,m,cohort,'c')
        placed=[]
        for r in z.itertuples():
            candidates=[0]+[v for i in range(1,8) for v in [i*.017,-i*.017]]
            # offsets are graphical packing; no change to any ordinate.
            def dist(dx,p):return ((dx-p[0])*65.5/6)**2+((r.Moran-p[1])*31/1.1)**2
            jitter=next((v for v in candidates if all(dist(v,p)>.43**2 for p in placed)),candidates[-1]);placed.append((jitter,r.Moran))
            ax.scatter(k+offset+jitter,r.Moran,s=size,marker=marker,color=COLOR[m],alpha=.55 if cohort=='Discovery' else .9,edgecolors='white',linewidths=.2,zorder=3)
            point_records.append({'panel':'c','cohort':cohort,'patient_id':r.patient_id,'mechanism':m,'Moran':r.Moran,'horizontal_offset':offset+jitter})
        med=float(z.Moran.median());ax.hlines(med,k+offset-.10,k+offset+.10,color=INK,lw=.9,zorder=4)
ax.axhline(0,color=LIGHT,lw=.6,zorder=0);ax.set(xlim=(-.55,5.55),ylim=(-.1,1),xticks=range(6),xticklabels=SHORT,yticks=[0,.5,1]);ax.set_ylabel("Patient Moran’s I",labelpad=2)

# d: all 15 unique edges, no regression/synthetic path.
heading('d','Agreement across the 15 mechanism pairs',88,98)
text(92,103.5,'Same edges as the consensus matrices',color=MUTED)
for x,label,mat,summary in [(98,'GSE194329',A,nullA),(141,'OCT',B,nullB)]:
    text(x+15.8,109,label,ha='center',weight='bold')
    ax=axes(x,115,31.5,31)
    ax.plot([-1,1],[-1,1],color=MUTED,lw=.65,ls=(0,(2,2)),zorder=0)
    for i,j in zip(*upper):
        first=float(disc.iloc[i,j]);second=float(mat.iloc[i,j]);ax.scatter(first,second,s=17,color=POS if first>=0 else NEG,edgecolors='white',linewidths=.35,zorder=3)
    ax.set(xlim=(-1,1),ylim=(-1,1),xticks=[-1,0,1],yticks=[-1,0,1]);ax.set_aspect('equal',adjustable='box')
    text(x+15.8,156,f'Similarity = {summary.similarity_observed:.3f}',ha='center')
text(135,151,'Discovery coupling',ha='center')
text(91,130,'Validation coupling',ha='center',rotation=90)

# e: threshold bars and observed endpoints, not null density or CI.
heading('e','Coupling exceeds frozen label nulls',3,165)
text(7,170.5,'1,000 permutations per primary validation',color=MUTED)
base.add_patch(Rectangle((8,175.4),2.7,1.2,facecolor=to_rgba(NEG,.17),edgecolor=NEG,lw=.65));text(12,176,'Null q95')
base.plot([36,36],[175,177],color=NEG,lw=.8,ls=(0,(1.5,1)));text(38,176,'q99')
base.scatter([61],[176],marker='o',s=19,color=POS);text(63,176,'Observed')
ax=axes(27,180,49,20)
for yy,label,s in [(1,'GSE194329',nullA),(0,'OCT',nullB)]:
    ax.barh(yy,s.null_q95,height=.28,facecolor=to_rgba(NEG,.17),edgecolor=NEG,linewidth=.7,zorder=2)
    ax.hlines(yy,s.null_q95,s.similarity_observed,color=POS,linewidth=.9,alpha=.7,zorder=1)
    ax.vlines(s.null_q99,yy-.25,yy+.25,color=NEG,lw=.8,ls=(0,(1.5,1)),zorder=3)
    ax.scatter(s.similarity_observed,yy,marker='o',s=28,color=POS,edgecolors='white',linewidths=.45,zorder=4)
    TEXT.append(ax.text(s.null_q95*.5,yy,f'{s.null_q95:.3f}',ha='center',va='center',color=INK,fontsize=6.5))
    TEXT.append(ax.text(s.similarity_observed,yy+.30,f'{s.similarity_observed:.3f}',ha='center',va='center',color=INK,fontsize=6.5))
    TEXT.append(ax.text(s.similarity_observed+.03,yy-.31,f'P = {s.empirical_P:.3f}',ha='right',va='center',color=INK,fontsize=6.5))
ax.set(xlim=(0,1.05),ylim=(-.55,1.55),yticks=[1,0],yticklabels=['GSE194329','OCT'],xticks=[0,.5,1]);ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0);ax.set_xlabel('Coupling similarity to discovery',labelpad=2)

# f: true patient-first FFPE distribution; input gene coverage is separate.
heading('f','FFPE provides sensitivity support',88,165)
text(92,170.5,'4 patients / 9 sections; patient-level summaries',color=MUTED)
text(92,176,'Frozen-gene coverage: 195/201 (97.0%)')
ax=axes(99,179,73,21)
for k,m in enumerate(M):
    zz=ffpe.loc[ffpe.mechanism==m].sort_values('patient_id');offsets=[-.18,-.06,.06,.18]
    violin(ax,zz.Moran.to_numpy(),k,.70,m,'FFPE','f')
    for offset,r in zip(offsets,zz.itertuples()):
        ax.scatter(k+offset,r.Moran,s=15,color=COLOR[m],edgecolors='white',linewidths=.25,zorder=3)
        point_records.append({'panel':'f','cohort':'FFPE','patient_id':r.patient_id,'mechanism':m,'Moran':r.Moran,'horizontal_offset':offset})
    med=float(zz.Moran.median());ax.hlines(med,k-.30,k+.30,color=INK,lw=.85,zorder=4)
ax.set(xlim=(-.55,5.55),ylim=(-.1,1),yticks=[0,.5,1],xticks=range(6),xticklabels=SHORT);ax.set_ylabel("Moran’s I",labelpad=2)
text(135.5,208,'Frozen coupling similarity = 0.807',ha='center')
pd.DataFrame(point_records).to_csv(DATA/'plotted_patient_points.tsv',sep='\t',index=False)
pd.DataFrame(VIOLIN_SUMMARIES).to_csv(DATA/'violin_summary.tsv',sep='\t',index=False)
pd.DataFrame(DENSITY_RECORDS).to_csv(DATA/'violin_display_density.tsv',sep='\t',index=False)

# Collect explicit text and actual visible axes labels for layout diagnostics.
fig.canvas.draw();renderer=fig.canvas.get_renderer()
labels=list(TEXT)
for ax in AXES:
    labels += ax.get_xticklabels()+ax.get_yticklabels()+[ax.xaxis.label,ax.yaxis.label,ax.title]
labels=list({id(t):t for t in labels if t.get_visible() and t.get_text().strip()}.values())
bounds=[]
for t in labels:
    bb=t.get_window_extent(renderer);bounds.append({'text':t.get_text(),'bounds':list(bb.bounds),'size_pt':t.get_fontsize()})
outside=[r for r in bounds if r['bounds'][0]<-.5 or r['bounds'][1]<-.5 or r['bounds'][0]+r['bounds'][2]>fig.bbox.width+.5 or r['bounds'][1]+r['bounds'][3]>fig.bbox.height+.5]
overlaps=[]
for i,aa in enumerate(bounds):
    x,y,w,h=aa['bounds']
    for bb in bounds[i+1:]:
        xx,yy,ww,hh=bb['bounds'];ix=min(x+w,xx+ww)-max(x,xx);iy=min(y+h,yy+hh)-max(y,yy)
        if ix>1 and iy>1:overlaps.append({'first':aa['text'],'second':bb['text'],'intersection_px':[ix,iy]})
for ext in ['pdf','svg']:fig.savefig(OUT/f'Figure6.{ext}')
plt.close(fig)
poppler="pdftoppm"
for dpi,suffix in [(600,''),(160,'_preview')]:subprocess.run([str(poppler),'-singlefile','-png','-r',str(dpi),str(OUT/'Figure6.pdf'),str(OUT/f'Figure6{suffix}')],check=True,capture_output=True)
for rel in ['R/12_validate_GSE194329.R','R/14_validate_GSE318562_OCT.R','R/16_validate_GSE318562_FFPE.R','R/validation_utils.R','09_validation_A_GSE194329/A3_coupling_similarity.rds','10_validation_B_GSE318562/B2_coupling_similarity.rds']:
    src=PROJECT/rel;REG[rel]={'source':str(src),'sha256':sha256(src.read_bytes()).hexdigest(),'role':'original frozen computation definition / RDS checked in audit'}
for name,digest in protected.items():assert sha256((ROOT/'prior_figures'/name).read_bytes()).hexdigest()==digest
(OUT/'DATA_REGISTRY.json').write_text(json.dumps(REG,ensure_ascii=False,indent=2),encoding='utf-8')
(OUT/'PALETTE.json').write_text(json.dumps(PALETTE,indent=2),encoding='utf-8')
audit={'page_mm':[W,H],'font_sizes_pt':sorted(set(r['size_pt'] for r in bounds)),'text_checked':len(bounds),'outside':outside,'text_overlaps':overlaps,'minimum_matrix_contrast':min(r['contrast'] for r in cell_records),'matrix_values':108,'primary_patient_counts':[33,5,5],'FFPE_patients':4,'FFPE_sections':9,'FFPE_rule':'mean within patient over sections, then median over patients','all15_edges_per_validation':True,'sim_A':float(nullA.similarity_observed),'sim_OCT':float(nullB.similarity_observed),'FFPE_gene_coverage':195/201,'FFPE_similarity':ffpe_sim,'raw_or_inferred_OCT_null_density':False,'originals_unchanged':True,'png_pixels':list(Image.open(OUT/'Figure6.png').size),'status':'author review pending'}
(OUT/'TECHNICAL_AUDIT.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(audit,ensure_ascii=False,indent=2))
