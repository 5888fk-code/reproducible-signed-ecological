from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import json
import subprocess

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.patches import Circle, FancyArrowPatch, Polygon, Rectangle
import numpy as np
import pandas as pd
from PIL import Image
from pypdf import PdfReader
from scipy.spatial import ConvexHull


OUT=Path(__file__).resolve().parent
ROOT=OUT.parent
F1=ROOT/'Figure1_DoubleColumn_180mm_20261111'
F2=ROOT/'Figure2_CNS_Revision_20261030'
FROZEN=ROOT/'GBM_Paper2_BiologicalDirections_Trajectory_MRI'
GLASS=ROOT/'Figure1_GLASS_20261111'/'data'
PAGE_HEIGHT=170
SOURCE_REGISTRY={}
TITLE='Figure1-2_Merged'


def track(path, use):
    SOURCE_REGISTRY[path.relative_to(ROOT).as_posix()]={
        'sha256':sha256(path.read_bytes()).hexdigest(),'use':use}
    return path


def read_json(path, use):
    return json.loads(track(path,use).read_text(encoding='utf-8'))


def baseline():
    path=track(F1/'build_figure1.py','a–c established layout and f approved path artwork')
    spec=spec_from_file_location('approved_figure1',path)
    module=module_from_spec(spec)
    spec.loader.exec_module(module)
    plt.close(module.fig)
    module.PAGE_H=PAGE_HEIGHT
    module.fig=plt.figure(figsize=(180/25.4,PAGE_HEIGHT/25.4),dpi=300,facecolor='white')
    module.base=module.fig.add_axes([0,0,1,1])
    module.base.set(xlim=(0,180),ylim=(PAGE_HEIGHT,0));module.base.axis('off')
    original_label=module.label

    def readable_label(x,y,value,size=6.5,**kw):
        return original_label(x,y,value,size=max(6.5,size),**kw)

    module.label=readable_label
    return module


def workflow(a, counts):
    a.heading('d','Sequential spatial validation',70,55.8)
    labels=[('Discovery','Spatial cohort','discovery'),('Validation A','GSE194329','A'),
            ('OCT validation','GSE318562','OCT'),('FFPE sensitivity','GSE318562','FFPE')]
    centers=(83.8,109.2,134.6,160.0)
    for i,(x,(title,accession,key)) in enumerate(zip(centers,labels),1):
        n=counts[key]
        a.label(x,63.7,title,size=6.5,weight='bold',ha='center')
        a.label(x,67.7,accession,size=6.0,ha='center')
        image_path=track(F2/'assets'/f'concept_specimen_{i}.png',f'd approved illustrative specimen {key}')
        with Image.open(image_path) as img:
            icon=np.array(img.convert('RGB'))
        ax=a.axes_for((x-10.2,70.6,20.4,17.2))
        ax.imshow(icon,interpolation='lanczos')
        a.label(x,90.6,f'{n["patients"]} patients',size=6.1,ha='center')
        a.label(x,94.4,f'{n["sections"]} sections',size=6.1,ha='center')
    for i,(left,right) in enumerate(zip(centers,centers[1:])):
        a.base.add_patch(FancyArrowPatch((left+9.4,79),(right-9.4,79),arrowstyle='-|>',
                                        linewidth=.72,mutation_scale=7,color='#4e697b',
                                        linestyle=(0,(2,1.8)) if i==2 else '-',shrinkA=0,shrinkB=0))
    a.label(centers[0],98.6,f'{counts["discovery"]["spots"]:,} spots',size=6.0,color=a.MUTED,ha='center')
    a.label(121.9,103.6,'Illustrative specimens · transfer without refitting',size=6.0,color=a.MUTED,ha='center')


def coupling(a):
    data=track(FROZEN/'07_discovery_coupling_geometry/consensus_coupling_matrix.tsv','e all frozen discovery couplings')
    w=pd.read_csv(data,sep='\t',index_col=0).loc[a.MECH,a.MECH].to_numpy()
    assert np.allclose(w,w.T) and np.isclose(w[0,3],.814821272341156) and np.isclose(w[3,5],-.640833787426662)
    a.heading('e','Frozen signed coupling',4,109.7)
    a.label(8,117,'Discovery consensus · 33 patients',size=6.2,color=a.MUTED)
    x0,y0,cell=43.2,123.7,6.5
    cmap=plt.get_cmap('RdBu_r');norm=Normalize(-1,1)
    for (i,j),value in np.ndenumerate(w):
        a.base.add_patch(Rectangle((x0+j*cell,y0+i*cell),cell,cell,facecolor=cmap(norm(value)),
                                   edgecolor='white',lw=.6,zorder=2))
        number=a.label(x0+(j+.5)*cell,y0+(i+.5)*cell,f'{value:.2f}' if i==j else f'{value:+.2f}',
                       size=6.0,color='white' if abs(value)>.54 else a.INK,ha='center',zorder=3)
        a.MATRIX_VALUES.append((number,cell))
    for i,(short,name) in enumerate(zip(a.SHORT,a.MECH)):
        a.label(x0-1.45,y0+(i+.5)*cell,short,size=6.0,color=a.COLOR[name],weight='bold',ha='right')
        a.label(x0+(i+.5)*cell,y0-2.45,short,size=6.0,color=a.COLOR[name],weight='bold',ha='center')
    bar=a.axes_for((85.1,134.0,1.45,18.0))
    bar.imshow(np.linspace(1,-1,400)[:,None],cmap=cmap,norm=norm,aspect='auto')
    a.label(85.8,130.8,'ρ',size=6.4,ha='center')
    for y,value in [(134,'+1'),(143,'0'),(152,'−1')]: a.label(87.3,y,value,size=6.5)

    cx,cy,r=19.3,143.9,10.7
    angles=np.deg2rad([-90,-30,30,90,150,210])
    coords=np.c_[cx+r*np.cos(angles),cy+r*np.sin(angles)]
    edges=sorted((abs(w[i,j]),i,j) for i in range(6) for j in range(i+1,6))
    for magnitude,i,j in edges:
        value=w[i,j]
        a.line(coords[i],coords[j],color=a.POS if value>0 else a.NEG,width=.25+2.1*magnitude,
               ls='-' if value>0 else (0,(2,1.6)),alpha=.74,zorder=2)
    for (x,y),name,short in zip(coords,a.MECH,a.SHORT):
        a.base.add_patch(Circle((x,y),1.95,facecolor=a.COLOR[name],edgecolor='white',lw=.65,zorder=5))
        if abs(x-cx)<.1:
            lx,ly,ha=x,y+(-3.5 if y<cy else 3.5),'center'
        else:
            lx,ly,ha=x+(3 if x>cx else -3),y,'left' if x>cx else 'right'
        a.label(lx,ly,short,size=6.0,color=a.COLOR[name],weight='bold',ha=ha,zorder=6)
    a.line((4.5,164),(7.8,164),color=a.POS,width=1.05)
    a.label(8.5,164,'Positive',size=6.5)
    a.line((19.5,164),(22.8,164),color=a.NEG,width=1.05,ls=(0,(2,1.6)))
    a.label(23.5,164,'Negative',size=6.5)
    a.label(43.2,165.6,'Edge width encodes |ρ|',size=6.0,color=a.MUTED)
    return w


def compact_concept(a):
    # Preserve the approved curved art with one uniform placement transform.
    scale=.80
    dx=145.3-scale*138.5
    dy=135.3-scale*123.5
    original_base,original_label=a.base,a.label
    overlay=a.fig.add_axes([0,0,1,1],facecolor='none')
    overlay.set(xlim=(-dx/scale,(180-dx)/scale),ylim=((PAGE_HEIGHT-dy)/scale,-dy/scale))
    overlay.axis('off')

    def compact_label(x,y,text,**kw):
        if text=='Conceptual schematic':
            return original_label(x,y,text,**kw)
        return None

    a.base,a.label=overlay,compact_label
    try:
        a.recurrence_schematic('#1960bd')
    finally:
        a.base,a.label=original_base,original_label


def recurrence(a, counts):
    pairs=counts['longitudinal']
    a.heading('f','Paired recurrence and heterogeneous change',94.5,109.7)
    a.label(98.5,116.4,f'GSE254145 ({pairs["discovery"]} pairs) → test Δs against frozen W',size=6.0)
    a.label(98.5,120.4,f'Independent bulk: GSE339484 ({pairs["GSE339484"]}) · GLASS ({pairs["GLASS"]})',size=6.0)
    audit=read_json(F1/'data/GLASS_matched_six_audit.json','f source subset and six-dimensional distances')
    proj=read_json(GLASS/'GLASS_panel_audit.json','f frozen primary PCA and score reconstruction')
    path=track(F1/'data/GLASS_matched_six.tsv','f all 12 measured GLASS endpoints')
    frame=pd.read_csv(path,sep='\t')
    assert frame.patient_id.nunique()==audit['displayed_pairs']==6 and audit['eligible_pairs']==pairs['GLASS']
    primary=frame[['primary_PC1','primary_PC2']].to_numpy()
    recur=frame[['recurrence_PC1','recurrence_PC2']].to_numpy()
    a.label(98.5,125.9,'GLASS · 6 pairs selected by primary similarity',size=6.0,color=a.MUTED)
    ax=a.axes_for((104,130.3,39.7,29))
    ax.set_axis_on()
    ax.spines[['top','right']].set_visible(False)
    for spine in ['bottom','left']:
        ax.spines[spine].set_color(a.MUTED);ax.spines[spine].set_linewidth(.55)
    ax.tick_params(axis='both',labelsize=6.5,length=2,pad=1.5,width=.55,color=a.MUTED,labelcolor=a.INK)
    ax.add_patch(Polygon(primary[ConvexHull(primary).vertices],closed=True,facecolor='#e1edf7',edgecolor='none',zorder=1))
    for case,start,end in zip(frame.case,primary,recur):
        ax.annotate('',xy=end,xytext=start,zorder=2,arrowprops=dict(
            arrowstyle='-|>',shrinkA=2.0,shrinkB=3.0,mutation_scale=6.4,lw=1.05,color=a.CASE_COLOR[case]))
    blue,coral='#1960bd','#b84836'
    ax.scatter(*primary.T,s=11,facecolors='white',edgecolors=blue,linewidths=.75,zorder=3)
    ax.scatter(*recur.T,s=15,marker='^',facecolors=coral,edgecolors='white',linewidths=.25,zorder=4)
    offsets=[(5,2),(-6,-5),(5,2),(5,-1),(-6,2),(5,2)]
    for case,end,(dx,dy) in zip(frame.case,recur,offsets):
        marker=ax.annotate(str(case),xy=end,xytext=(dx,dy),textcoords='offset points',fontsize=7,
                           fontweight='bold',ha='right' if dx<0 else 'left',va='center',color=a.CASE_COLOR[case])
        a.TEXT.append(marker)
    ax.set(xlim=(-.12,1.01),ylim=(-.25,.55),xticks=[0,.25,.5,.75,1],yticks=[-.2,0,.2,.4])
    ax.set_xticklabels(['0','0.25','0.5','0.75','1.0'])
    ax.set_aspect('equal',adjustable='box',anchor='W')
    a.TEXT.extend(ax.get_xticklabels()+ax.get_yticklabels())
    pc1,pc2=proj['primary_variance_fraction_PC1_PC2']
    a.TEXT.append(ax.set_xlabel(f'PC1 ({pc1:.1%})',fontsize=6.5,labelpad=1.3))
    a.TEXT.append(ax.set_ylabel(f'PC2 ({pc2:.1%})',fontsize=6.5,labelpad=1.0))
    a.base.scatter([149.0],[126.2],s=13,facecolors='white',edgecolors=blue,linewidths=.75)
    a.label(151.2,126.2,'Primary',size=6)
    a.base.scatter([149.0],[130.1],s=16,marker='^',facecolors=coral,edgecolors='none')
    a.label(151.2,130.1,'Recurrence',size=6)
    compact_concept(a)
    a.label(145.5,156.5,'Median pairwise distance',size=6.5,color=a.MUTED)
    a.label(148.5,161.3,f'{audit["primary_pairwise_median_distance"]:.2f}',size=6.6,weight='bold',color=blue)
    a.base.add_patch(FancyArrowPatch((157,161.3),(163.8,161.3),arrowstyle='-|>',linewidth=.65,
                                    mutation_scale=7,color=a.MUTED,shrinkA=0,shrinkB=0))
    a.label(166,161.3,f'{audit["recurrence_pairwise_median_distance"]:.2f}',size=6.6,weight='bold',color=coral)
    a.label(145.5,165.6,'Primary-SD units · six programs',size=6.5,color=a.MUTED)
    return audit


def main():
    a=baseline()
    for path in sorted((F1/'data').glob('Pt*_spatial.tsv')): track(path,'a,b measured spot-level inputs')
    for path in sorted((F1/'assets').glob('Pt*')): track(path,'a,b registered histology, scaling or spot coordinates')
    for suffix in ('pdf','svg'):
        track(ROOT/'Figure1_NoFrames_20261101'/f'Figure1.{suffix}','c approved vector crop')
    for suffix in ('pdf','svg','png'):
        track(F2/f'Figure2.{suffix}','approved source for the cohort design')
    counts=read_json(F2/'data/cohort_counts.json','d,f approved, frozen cohort and spot counts')
    a.panel_a();a.panel_b()
    a.heading('c','Invariant residual state space',4,55.8)
    a.label(8,62.4,'Pᵣ = UUᵀ = (UQ)(UQ)ᵀ · d = 8',size=6.4,color=a.MUTED)
    a.label(8,103.6,'Six oblique directions · d = 7, 9 sensitivity',size=6.1,color=a.MUTED)
    workflow(a,counts)
    w=coupling(a)
    glass=recurrence(a,counts)
    issues,min_padding=a.audit_layout()
    assert not issues,issues
    for ext in ('pdf','svg'):
        a.fig.savefig(OUT/f'Figure1.{ext}')
    a.HERE=OUT
    a.insert_approved_panels()
    for ext in ('pdf','svg'):
        (OUT/f'Figure1.{ext}').replace(OUT/f'{TITLE}.{ext}')
    poppler="pdftoppm"
    for dpi,suffix in [(600,''),(150,'_preview')]:
        subprocess.run([str(poppler),'-singlefile','-png','-r',str(dpi),str(OUT/f'{TITLE}.pdf'),str(OUT/f'{TITLE}{suffix}')],
                       check=True,capture_output=True)
    pdf_page,=PdfReader(OUT/f'{TITLE}.pdf').pages
    page_mm=np.array([float(pdf_page.mediabox.width),float(pdf_page.mediabox.height)])*25.4/72
    assert np.allclose(page_mm,[180,PAGE_HEIGHT])
    png=Image.open(OUT/f'{TITLE}.png')
    assert all(abs(dpi-600)<.02 for dpi in png.info['dpi'])
    checks={'page_mm':page_mm.round(6).tolist(),'png_pixels':png.size,'layout_issues':issues,
            'regular_text_pt':[6.5,7],'case_labels_pt':7,'matrix_cell_mm':6.5,
            'matrix_cells':w.size,'network_edges':int(np.triu(np.ones(w.shape),1).sum()),
            'matrix_min_side_padding_mm':round(min_padding,3),'glass_pairs':glass['displayed_pairs'],
            'source_cohort_counts':counts,'text_boxes_checked':len(a.TEXT)}
    (OUT/'TECHNICAL_AUDIT.json').write_text(json.dumps(checks,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    (OUT/'DATA_REGISTRY.json').write_text(json.dumps(SOURCE_REGISTRY,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(checks,ensure_ascii=False,indent=2))


if __name__=='__main__':
    main()
