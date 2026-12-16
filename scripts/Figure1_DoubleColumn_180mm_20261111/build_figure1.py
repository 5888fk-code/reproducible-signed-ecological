import os
from pathlib import Path
import json
import re
import copy
from io import BytesIO
from itertools import combinations
from scipy.spatial import ConvexHull, Delaunay, cKDTree
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import Normalize, LinearSegmentedColormap, to_rgb
from matplotlib.patches import Circle, FancyArrowPatch, PathPatch, Rectangle, Polygon
from matplotlib.path import Path as MplPath
from PIL import Image
from lxml import etree as E

HERE=Path(__file__).resolve().parent
MECH=['VASCULAR','HYPOXIA','IMMUNE','ECM','NEURAL','REACTIVE']
SHORT=['VAS','HYP','IMM','ECM','NEU','REA']
COLOR=dict(zip(MECH,['#1960bd','#e99d00','#168739','#6e7479','#6332a5','#07939a']))
CASE_COLOR={1:'#235aa6',2:'#a64276',3:'#6944a4',4:'#117f72',5:'#ac6412',6:'#54732a'}
SCHEMATIC_COLORS=('#70439a','#087f78','#ad541d')
INK='#14171b'
MUTED='#56616d'
POS='#cb3024'
NEG='#246ab9'
PAGE_W,PAGE_H=180,160
plt.rcParams.update({'font.family':'Arial','font.size':6.5,'svg.fonttype':'none','pdf.fonttype':42,
                     'axes.unicode_minus':False,'savefig.facecolor':'white','path.simplify':False,
                     'mathtext.fontset':'custom','mathtext.rm':'Arial','mathtext.it':'Arial:italic',
                     'mathtext.bf':'Arial:bold'})
fig=plt.figure(figsize=(PAGE_W/25.4,PAGE_H/25.4),dpi=600,facecolor='white')
base=fig.add_axes([0,0,1,1]);base.set(xlim=(0,PAGE_W),ylim=(PAGE_H,0));base.axis('off')
TEXT=[]
MATRIX_VALUES=[]


def label(x,y,value,size=6.5,color=INK,weight='normal',ha='left',va='center',**kw):
    value=value.replace('F₀',r'$F_0$').replace('U₈',r'$U_8$').replace('Pᵣ',r'$P_R$').replace('∝',r'$\propto$')
    obj=base.text(x,y,value,fontsize=size,color=color,weight=weight,ha=ha,va=va,**kw)
    TEXT.append(obj)
    return obj


def heading(letter,title,x,y):
    label(x,y,letter,size=8,weight='bold',va='top')
    label(x+4.0,y+.14,title,size=7.0,weight='bold',va='top')


def line(a,b,color=MUTED,width=.65,**kw):
    base.plot([a[0],b[0]],[a[1],b[1]],color=color,lw=width,**kw)


def axes_for(box):
    x,y,w,h=box
    ax=fig.add_axes([x/PAGE_W,1-(y+h)/PAGE_H,w/PAGE_W,h/PAGE_H])
    ax.axis('off')
    return ax


def load_spatial(sample):
    data=pd.read_csv(HERE/f'data/{sample}_spatial.tsv',sep='\t')
    scale=json.loads((HERE/f'assets/{sample}_scalefactors.json').read_text())
    positions=pd.read_csv(HERE/f'assets/{sample}_positions.csv',header=None,
                          names=['barcode','in_tissue','array_row','array_col','pxl_row','pxl_col'])
    ref=positions.set_index('barcode').loc[data.barcode]
    assert np.array_equal(data.pxl_row,ref.pxl_row) and np.array_equal(data.pxl_col,ref.pxl_col)
    assert (ref.in_tissue==1).all()
    return data,scale,np.array(Image.open(HERE/f'assets/{sample}_histology.png'))


SPATIAL={sample:load_spatial(sample) for sample in [os.environ["P2_SAMPLE_1"],os.environ["P2_SAMPLE_2"],'selected section2','selected section4']}
CLIP_A=3.0
FMIN,FMAX=-1.5,1.5
DIV=LinearSegmentedColormap.from_list('expression',[
    (0,'#103a76'),(.355,'#2476b0'),(.467,'#9bc4df'),(.5,'#fffdf8'),
    (.533,'#edae9e'),(.645,'#bc3549'),(1,'#8e1730')],N=1024)
FCMAP=LinearSegmentedColormap.from_list('shared_field',['#14518d','#619bc8','#b9d3e9','#f0f5fb'])
SCALE_RECORDS=[]


def spatial_map(sample,field,box,cmap,norm,scale_bar=False):
    data,scale,background=SPATIAL[sample]
    sf=scale['tissue_hires_scalef']
    x,y=data.pxl_col.to_numpy()*sf,data.pxl_row.to_numpy()*sf
    diameter=scale['spot_diameter_fullres']*sf
    # Crop context around all retained spots, preserving the whole spatial extent.
    margin=2.0*diameter
    xmin=max(0,np.min(x)-margin);xmax=min(background.shape[1],np.max(x)+margin)
    ymin=max(0,np.min(y)-margin);ymax=min(background.shape[0],np.max(y)+margin)
    ax=axes_for(box)
    # The background is cropped to the geometric tissue footprint. Its pixel
    # values and orientation remain unchanged. One downsample sets >600 dpi at
    # the largest map display size while avoiding repeated full-resolution scans.
    thumb=Image.fromarray(background)
    thumb.thumbnail((1000,1000),Image.Resampling.LANCZOS)
    artist=ax.imshow(thumb,extent=(0,background.shape[1],background.shape[0],0),alpha=.24,
                      interpolation='none',zorder=0)
    points=np.c_[x,y]
    triangles=Delaunay(points).simplices
    pitch=np.median(cKDTree(points).query(points,k=2)[0][:,1])
    selected=[]
    for ids in triangles:
        triangle=points[ids]
        if max(np.linalg.norm(triangle[j]-triangle[(j+1)%3]) for j in range(3))<2.2*pitch:
            selected.append(MplPath(np.vstack([triangle,triangle[0]]),[1,2,2,79]))
    footprint=MplPath.make_compound_path(*selected)
    artist.set_clip_path(PathPatch(footprint,transform=ax.transData))
    ax.set(xlim=(xmin,xmax),ylim=(ymax,ymin),aspect='equal')
    actual_w=min(box[2],box[3]*(xmax-xmin)/(ymax-ymin))
    spot_diameter_pt=diameter/(xmax-xmin)*actual_w*72/25.4
    ax.scatter(x,y,c=data[field],cmap=cmap,norm=norm,s=(spot_diameter_pt*1.04)**2,
               marker='o',linewidths=0,alpha=1,zorder=2,rasterized=False)
    if scale_bar:
        # Physical estimate from deposited diameter and nominal 55 µm Visium spots.
        pixels_per_mm=1000/55*diameter
        bar=.5*pixels_per_mm
        bar_width=bar/(xmax-xmin)*actual_w
        xb=box[0]+.8;yb=41.4
        line((xb,yb),(xb+bar_width,yb),color=INK,width=1)
        label(xb+bar_width+1.1,yb,'~0.5 mm',size=6.0)
        SCALE_RECORDS.append({'sample':sample,'nominal_spot_um':55,'scale_bar_mm':.5,
                              'hires_spot_diameter_px':diameter,'hires_scale':sf})
    return ax


def horizontal_colorbar(x,y,w,cmap,norm,ticks,title):
    ax=axes_for((x,y,w,1.15))
    ax.imshow(np.linspace(norm.vmin,norm.vmax,400)[None],aspect='auto',cmap=cmap,norm=norm,
              extent=(norm.vmin,norm.vmax,0,1))
    ax.set_axis_off()
    for tick,value in ticks:
        label(x+w*(tick-norm.vmin)/(norm.vmax-norm.vmin),y+3.4,value,size=6.0,ha='center')
    label(x+w/2,y+6.7,title,size=6.0,ha='center',color=MUTED)


def panel_a():
    heading('a','Measured spatial decomposition',4,3)
    label(8,9.9,'GSE235672 · selected section2 · 1,887 spots',size=6.2,color=MUTED)
    labels=['CLU expression','F₀-associated','d = 8 residual','Remainder']
    fields=['observed','F0_associated','residual_d8','remainder']
    for i,(name,field) in enumerate(zip(labels,fields)):
        x=5.5+i*27.6
        label(x+11.2,15.3,name,size=6.3,ha='center')
        spatial_map('selected section2',field,(x,17.5,22.4,23.6),DIV,Normalize(-CLIP_A,CLIP_A),scale_bar=(i==0))
        if i<3:label(x+25,29.3,'=' if i==0 else '+',size=7,weight='bold',ha='center')
    horizontal_colorbar(8.5,44.0,25,DIV,Normalize(-CLIP_A,CLIP_A),[(-3,'−3'),(0,'0'),(3,'+3')],'Expression z')
    label(73.7,46.3,'Observed = fitted F₀ + U₈z + ε',size=6.5,ha='center')


def panel_b():
    heading('b','Shared field across patients',122,3)
    for sample,x,y in [(os.environ["P2_SAMPLE_1"],124,11.7),(os.environ["P2_SAMPLE_2"],151.5,11.7),('selected section2',124,29.3),('selected section4',151.5,29.3)]:
        label(x+10.8,y-2.3,sample,size=6.3,ha='center')
        spatial_map(sample,'F0_score',(x,y,21.6,13.0),FCMAP,Normalize(FMIN,FMAX),scale_bar=False)
    horizontal_colorbar(136,44.0,25.5,FCMAP,Normalize(FMIN,FMAX),[(-1.5,'−1.5'),(0,'0'),(1.5,'+1.5')],'F₀ score')


def panel_c():
    heading('c','Invariant residual state space',4,55.8)
    label(8,62.4,'Pᵣ = UUᵀ = (UQ)(UQ)ᵀ · d = 8',size=6.4,color=MUTED)
    # Approved panel-c artwork is inserted vector-for-vector after composition.
    label(8,103.6,'Oblique biological program directions',size=6.1,color=MUTED)


def panel_d(matrix):
    heading('d','Signed coupling among programs',72,55.8)
    label(76,62.4,'Frozen discovery consensus · 33 patients',size=6.2,color=MUTED)
    cx,cy,r=92.4,83,12.4
    angle=np.deg2rad([-90,-30,30,90,150,210])
    positions=np.c_[cx+r*np.cos(angle),cy+r*np.sin(angle)]
    # Weak connections remain visible. Opacity is fixed to keep width interpretable.
    edges=sorted([(abs(matrix[i,j]),i,j) for i in range(6) for j in range(i+1,6)])
    for magnitude,i,j in edges:
        value=matrix[i,j]
        line(positions[i],positions[j],color=POS if value>0 else NEG,width=.25+2.5*magnitude,
             ls='-' if value>0 else (0,(2,1.6)),alpha=.72,zorder=2)
    for i,(name,short,(x,y)) in enumerate(zip(MECH,SHORT,positions)):
        base.add_patch(Circle((x,y),2.35,facecolor=COLOR[name],edgecolor='white',lw=.8,zorder=5))
        dx,dy=x-cx,y-cy
        if abs(dx)<.1:lx,ly,ha=x,y+(4.0 if dy>0 else -4.0),'center'
        else:lx,ly,ha=x+(3.6 if dx>0 else -3.6),y,'left' if dx>0 else 'right'
        label(lx,ly,short,size=6.1,color=COLOR[name],weight='bold',ha=ha,zorder=6)
    # Show the complete symmetric matrix, including the self-correlation diagonal.
    cell=6.2;x0=126.4;y0=68.6
    cmap=plt.get_cmap('RdBu_r');norm=Normalize(-1,1)
    for i in range(6):
        for j in range(6):
            value=matrix[i,j]
            base.add_patch(Rectangle((x0+j*cell,y0+i*cell),cell,cell,facecolor=cmap(norm(value)),
                                     edgecolor='white',lw=.6,zorder=2))
            value_label=f'{value:.2f}' if i==j else f'{value:+.2f}'
            number=label(x0+(j+.5)*cell,y0+(i+.5)*cell,value_label,size=6.0,
                         color='white' if abs(value)>.54 else INK,ha='center',zorder=3)
            MATRIX_VALUES.append((number,cell))
        label(x0-1.5,y0+(i+.5)*cell,SHORT[i],size=6.0,color=COLOR[MECH[i]],ha='right',weight='bold')
    for j in range(6):label(x0+(j+.5)*cell,y0-2.4,SHORT[j],size=6.0,color=COLOR[MECH[j]],ha='center',weight='bold')
    label(168.8,76.7,'ρ',size=6.5,ha='center')
    ax=axes_for((168,80.4,1.5,17.2))
    ax.imshow(np.linspace(1,-1,400)[:,None],cmap=cmap,norm=norm,aspect='auto')
    for y,t in [(80.4,'+1'),(89,'0'),(97.6,'−1')]:label(170.5,y,t,size=6.0)
    line((76,101.7),(81,101.7),color=POS,width=1.05)
    label(82,101.7,'Positive',size=6.0)
    line((95,101.7),(100,101.7),color=NEG,width=1.05,ls=(0,(2,1.6)))
    label(101,101.7,'Negative',size=6.0)
    label(76,106.4,'Edge width encodes |ρ|',size=6.0,color=MUTED)


def panel_e():
    audit=json.loads((HERE/'data/GLASS_matched_six_audit.json').read_text(encoding='utf-8'))
    source=HERE.parent/'Figure1_GLASS_20261111/data/GLASS_panel_audit.json'
    projection=json.loads(source.read_text(encoding='utf-8'))
    states=pd.read_csv(HERE/'data/GLASS_matched_six.tsv',sep='\t')
    assert len(states)==audit['displayed_pairs']==6 and states.patient_id.is_unique
    p=states[['primary_PC1','primary_PC2']].to_numpy()
    r=states[['recurrence_PC1','recurrence_PC2']].to_numpy()
    blue,coral='#1960bd','#b84836'
    heading('e','Similar primary states, heterogeneous recurrence',4,111.5)
    label(8,118.1,'GLASS · 6 pairs selected by primary similarity',size=6.2,color=MUTED)
    ax=axes_for((15,123,47,30))
    ax.set_axis_on()
    for spine in ['top','right']:ax.spines[spine].set_visible(False)
    for spine in ['bottom','left']:
        ax.spines[spine].set_color(MUTED);ax.spines[spine].set_linewidth(.55)
    ax.tick_params(axis='both',labelsize=6.1,length=2,pad=1.5,width=.55,color=MUTED,labelcolor=INK)
    ax.add_patch(Polygon(p[ConvexHull(p).vertices],closed=True,facecolor='#e1edf7',edgecolor='none',zorder=1))
    for case,start,end in zip(states.case,p,r):
        ax.annotate('',xy=end,xytext=start,zorder=2,arrowprops=dict(
            arrowstyle='-|>',shrinkA=2.0,shrinkB=3.0,mutation_scale=6.5,lw=1.05,color=CASE_COLOR[case]))
    ax.scatter(p[:,0],p[:,1],s=11,facecolors='white',edgecolors=blue,linewidths=.75,zorder=3)
    ax.scatter(r[:,0],r[:,1],s=15,marker='^',facecolors=coral,edgecolors='white',linewidths=.25,zorder=4)
    case_offsets=[(5,2),(-6,-5),(5,2),(5,-1),(-6,2),(5,2)]
    for case,end,(dx,dy) in zip(states.case,r,case_offsets):
        obj=ax.annotate(str(case),xy=end,xytext=(dx,dy),textcoords='offset points',
                        fontsize=6.5,fontweight='bold',ha='right' if dx<0 else 'left',va='center',color=CASE_COLOR[case])
        TEXT.append(obj)
    ax.set(xlim=(-.12,1.01),ylim=(-.25,.55),xticks=[0,.25,.5,.75,1],yticks=[-.2,0,.2,.4])
    ax.set_xticklabels(['0','0.25','0.5','0.75','1.0'])
    TEXT.extend(ax.get_xticklabels()+ax.get_yticklabels())
    assert np.all((np.vstack([p,r])>[-.12,-.25]) & (np.vstack([p,r])<[1.01,.55]))
    ax.set_aspect('equal',adjustable='box',anchor='W')
    pc1,pc2=projection['primary_variance_fraction_PC1_PC2']
    TEXT.append(ax.set_xlabel(f'PC1 ({pc1:.1%})',fontsize=6.5,labelpad=1.5))
    TEXT.append(ax.set_ylabel(f'PC2 ({pc2:.1%})',fontsize=6.5,labelpad=1.2))
    base.scatter([63],[133.9],s=13,facecolors='white',edgecolors=blue,linewidths=.7)
    label(65.2,133.9,'Primary',size=6.3)
    base.scatter([63],[140.1],s=17,marker='^',facecolors=coral,edgecolors='none')
    label(65.2,140.1,'Recurrence',size=6.3)

    label(87.5,123.5,'Spread across six programs',size=6.7,weight='bold')
    label(87.5,128.9,'Median distance between patients',size=6.1,color=MUTED)
    for y,stage,color,key in [(136.5,'Primary',blue,'primary'),(144.1,'Recurrence',coral,'recurrence')]:
        distance=audit[f'{key}_pairwise_median_distance']
        label(87.5,y,stage,size=6.3)
        bar=7.6*distance
        base.add_patch(Rectangle((103.3,y-.65),bar,1.3,facecolor=color,edgecolor='none'))
        label(105.0+bar,y,f'{distance:.2f}',size=6.5,weight='bold')
    label(103.3,150.4,'Primary-SD units',size=6.0,color=MUTED)

    recurrence_schematic(blue)
    return audit


def recurrence_schematic(primary_color):
    # The projected surface is adapted from the early Figure 1e landscape.
    def place(x,y):
        return np.stack((138.5+.87*(x-151.4),123.6+.87*(y-133.0)),axis=-1)

    def fit(u,v):
        height=.24*np.exp(-((u+.35)**2/.22+(v-.13)**2/.48))
        height-=.17*np.exp(-((u-.37)**2/.28+(v+.12)**2/.33))
        height+=.09*np.cos(3*u+v)
        x=151.4+44.6*(u+.28*v+1.2)/2.4
        y=133.0+30.4*(.39*v-1.05*height+.68)/1.36
        return place(x,y)

    angles=np.linspace(0,2*np.pi,73)
    radius=1+.05*np.sin(3*angles)+.025*np.cos(5*angles)
    rings=np.linspace(0,1,16)[:,None]*radius
    mesh=fit(rings*np.cos(angles),rings*np.sin(angles))
    faces=np.stack([mesh[:-1,:-1],mesh[1:,:-1],mesh[1:,1:],mesh[:-1,1:]],axis=2)
    u=(rings[1:,1:]+rings[:-1,:-1])/2*np.cos((angles[:-1]+angles[1:])/2)
    v=(rings[1:,1:]+rings[:-1,:-1])/2*np.sin((angles[:-1]+angles[1:])/2)
    shade=np.clip(.5+.3*u-.25*v,0,1).reshape(-1,1)
    pale,darker=np.array(to_rgb('#f6f9fc')),np.array(to_rgb('#d4e4f1'))
    colors=darker*(1-shade)+pale*shade
    base.add_collection(PolyCollection(faces.reshape(-1,4,2),facecolors=colors,
                                       edgecolors='none',antialiased=False,zorder=0))
    outline=PathPatch(MplPath(mesh[-1],closed=True),transform=base.transData)
    t=np.linspace(-1,1,100)
    for fixed in np.linspace(-.8,.8,8):
        span=t*np.sqrt(1-fixed**2)
        for xy,color,alpha in [(fit(span,fixed),'#9fbcd4',.43),(fit(fixed,span),'white',.8)]:
            contour=base.plot(*xy.T,color=color,lw=.35,alpha=alpha,zorder=1)[0]
            contour.set_clip_path(outline)

    origin=fit(-.70,.02)
    endpoints=[fit(.57,-.66),fit(.80,-.11),fit(.53,.67)]
    controls=[((166,137.4),(173,138.7)),
              ((169.5,143.4),(176.5,154.8)),
              ((163.6,152.7),(177,151.3))]
    for end,(first,second),color in zip(endpoints,controls,SCHEMATIC_COLORS):
        first,second=place(*first),place(*second)
        tangent=end-second
        tip=end-1.18*tangent/np.linalg.norm(tangent)
        points=[origin,first,second,tip]
        path=MplPath(points,[MplPath.MOVETO]+[MplPath.CURVE4]*3)
        base.add_patch(FancyArrowPatch(path=path,arrowstyle='-|>',mutation_scale=6.5,
                                       lw=1.05,color=color,zorder=3))
    base.scatter(*origin,s=15,facecolors='white',edgecolors=primary_color,linewidths=.85,zorder=4)
    base.scatter(*np.array(endpoints).T,s=18,marker='^',color=SCHEMATIC_COLORS,
                 edgecolors='white',linewidths=.25,zorder=4)
    label(158,123.5,'Conceptual schematic',size=6.4,ha='center')
    label(138.2,149.8,'Common start',size=6.0,color=MUTED)
    label(176.8,149.8,'Recurrence states',size=6.0,ha='right',color=MUTED)


def insert_approved_panels():
    # Reuse the c artwork.
    # Source rectangles use top-left coordinates in points, placements use mm.
    crops=[('c',(25,162,176,100),(4.6,67.8,56.4))]
    factor=72/25.4
    # A single reusable source group retains original text, paths and images.
    source=E.parse(str(HERE.parent/'Figure1_NoFrames_20261101/Figure1.svg')).getroot()
    final=E.parse(str(HERE/'Figure1.svg'))
    namespace='http://www.w3.org/2000/svg'
    svg_tag=lambda name:'{'+namespace+'}'+name
    definitions=E.SubElement(final.getroot(),svg_tag('defs'))
    master=E.SubElement(definitions,svg_tag('g'),id='approved_figure_master')
    ids={e.get('id'):'approved_master_'+e.get('id') for e in source.iter() if e.get('id')}
    local_url=re.compile(r'url\(#([^)]*)\)')
    for element in source.iter():
        for key,value in list(element.attrib.items()):
            if key=='id':element.set(key,ids[value])
            else:
                value=local_url.sub(lambda match:f'url(#{ids.get(match[1],match[1])})',value)
                if value.startswith('#') and value[1:] in ids:value='#'+ids[value[1:]]
                element.set(key,value)
    for element in source:master.append(copy.deepcopy(element))
    for name,(left,top,width,height),(x,y,w) in crops:
        nested=E.SubElement(final.getroot(),svg_tag('svg'),id='restored_panel_'+name,
                            x=str(x*factor),y=str(y*factor),width=str(w*factor),
                            height=str(w*height/width*factor),viewBox=f'{left} {top} {width} {height}',overflow='hidden')
        E.SubElement(nested,svg_tag('use'),{'{http://www.w3.org/1999/xlink}href':'#approved_figure_master'})
    final.write(str(HERE/'Figure1.svg'),encoding='utf-8',xml_declaration=True)
    # PDF crop/merge preserves the same original vector diagram and text objects.
    from pypdf import PdfReader,PdfWriter,Transformation
    from pypdf.generic import RectangleObject
    page=PdfReader(str(HERE/'Figure1.pdf')).pages[0]
    approved=PdfReader(str(HERE.parent/'Figure1_NoFrames_20261101/Figure1.pdf'))
    master_page=approved.pages[0]
    for _,(left,top,width,height),(x,y,w) in crops:
        crop=copy.copy(master_page)
        old_height=float(crop.mediabox.height)
        crop.mediabox=RectangleObject([left,old_height-top-height,left+width,old_height-top])
        crop.cropbox=copy.copy(crop.mediabox)
        scale=w*factor/width
        tx=x*factor-scale*left
        ty=(PAGE_H-y-w*height/width)*factor-scale*(old_height-top-height)
        page.merge_transformed_page(crop,Transformation().scale(scale).translate(tx,ty),over=True)
    writer=PdfWriter();writer.add_page(page)
    buffer=BytesIO();writer.write(buffer)
    (HERE/'Figure1.pdf').write_bytes(buffer.getvalue())


def audit_layout():
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    issues=[]
    px_per_mm=fig.dpi/25.4
    text_boxes=[(obj.get_text(),obj.get_window_extent(renderer)) for obj in TEXT]
    for value,box in text_boxes:
        if box.x0<0 or box.y0<0 or box.x1>fig.bbox.width or box.y1>fig.bbox.height:
            issues.append({'text':value,'issue':'outside canvas'})
    for (left,a),(right,b) in combinations(text_boxes,2):
        shared_width=min(a.x1,b.x1)-max(a.x0,b.x0)
        shared_height=min(a.y1,b.y1)-max(a.y0,b.y0)
        if min(shared_width,shared_height)>.12*px_per_mm:
            issues.append({'text':[left,right],'issue':'overlapping text bounds'})
    min_cell_padding=min((cell-obj.get_window_extent(renderer).width/px_per_mm)/2
                         for obj,cell in MATRIX_VALUES)
    if min_cell_padding<.30:
        issues.append({'issue':'insufficient horizontal padding in the matrix'})
    return issues,min_cell_padding


def main():
    matrix=pd.read_csv(HERE/'data/consensus_coupling_matrix.tsv',sep='\t',index_col=0).loc[MECH,MECH].to_numpy()
    assert np.allclose(matrix,matrix.T) and np.isclose(matrix[0,3],.814821272341156)
    assert np.isclose(matrix[3,5],-.640833787426662)
    panel_a();panel_b();panel_c();panel_d(matrix)
    glass=panel_e()
    issues,matrix_padding=audit_layout()
    assert not issues,issues
    fig.savefig(HERE/'Figure1.svg')
    fig.savefig(HERE/'Figure1.pdf')
    insert_approved_panels()
    import subprocess
    pdftoppm=os.environ.get("PDFTOPPM","pdftoppm")
    for dpi,name in [(600,'Figure1'),(150,'Figure1_preview')]:
        subprocess.run([str(pdftoppm),'-singlefile','-png','-r',str(dpi),str(HERE/'Figure1.pdf'),str(HERE/name)],check=True)
    Image.open(HERE/'Figure1_preview.png').convert('L').save(HERE/'Figure1_grayscale_QA.png')
    svg=E.parse(str(HERE/'Figure1.svg'))
    ns={'s':'http://www.w3.org/2000/svg'}
    maps=[]
    for sample,(data,scale,image) in SPATIAL.items():
        maps.append({'sample':sample,'spots':len(data),'image_width':image.shape[1],'image_height':image.shape[0],
                     'coordinate_registration':'exact match to public barcode table',
                     'F0_display_clipped_spots':int(((data.F0_score<FMIN)|(data.F0_score>FMAX)).sum())})
    checks={'layout_issues':issues,'maps':maps,'scale_bars':SCALE_RECORDS,
            'dimensions_mm':[PAGE_W,PAGE_H],'png_dpi':600,
            'panel_letter_pt':8,'panel_title_pt':7,'ordinary_text_pt':[6,7],
            'coupling_matrix_cell_mm':6.2,'min_matrix_text_padding_per_side_mm':round(matrix_padding,3),
            'editable_svg_text_nodes':len(svg.xpath('//s:text',namespaces=ns)),
            'vector_spot_symbols':True,'coupling_edges':15,'coupling_matrix_cells':36,
            'a_color_mapping':'higher-contrast shared diverging ramp at original display limits',
            'reporter':'CLU, largest absolute frozen F0 loading',
            'a_signed_display_limits':[-CLIP_A,CLIP_A],'b_score_display_limits':[FMIN,FMAX],
            'H&E_background_alpha':.24,'spot_alpha':1,
            'H&E_display':'globally downsampled to 1000px, clipped to retained-spot geometric footprint',
            'panel_c':'approved diagram reused as cropped native SVG/PDF vectors',
            'conceptual_art':['c','e common primary state with three distinct recurrence states'],'panel_e':glass}
    (HERE/'TECHNICAL_AUDIT.json').write_text(json.dumps(checks,ensure_ascii=False,indent=2),encoding='utf-8')
    (HERE/'PALETTE.json').write_text(json.dumps({'programs':COLOR,'coupling_positive':POS,'coupling_negative':NEG,
                                                'expression':[DIV(0),DIV(.5),DIV(1.0)],'shared_field':['#14518d','#f0f5fb'],
                                                'paired_stages':{'primary':'#1960bd','recurrence':'#b84836'},
                                                'patient_arrows':CASE_COLOR,'schematic_routes':SCHEMATIC_COLORS},indent=2),encoding='utf-8')
    print(json.dumps(checks,ensure_ascii=False,indent=2))


if __name__=='__main__':main()
