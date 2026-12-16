from collections import Counter
from hashlib import sha256
from io import BytesIO
from itertools import combinations
from pathlib import Path
import copy
import json
import re
import subprocess

from lxml import etree as E
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, to_rgba
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd
from PIL import Image
from pypdf import PdfReader, PdfWriter, Transformation
from pypdf.generic import RectangleObject


OUT=Path(__file__).resolve().parent
ROOT=OUT.parent
PROJECT=ROOT/'GBM_Paper2_BiologicalDirections_Trajectory_MRI'
WIDTH,HEIGHT=180,130
MECH=['VASCULAR','HYPOXIA','IMMUNE','ECM','NEURAL','REACTIVE']
COLOR=dict(zip(MECH,['#1960bd','#e99d00','#168739','#6e7479','#6332a5','#07939a']))
MARKERS=['o','s','^','D','v','P']
STYLES=['-','--','-.',':','-','--']
INK,MUTED='#14171b','#56616d'
SOURCE={}
TEXT=[]
AXES=[]
plt.rcParams.update({'font.family':'Arial','font.size':6.5,'svg.fonttype':'none','pdf.fonttype':42,
                     'axes.unicode_minus':False,'savefig.facecolor':'white','path.simplify':False})
fig=plt.figure(figsize=(WIDTH/25.4,HEIGHT/25.4),dpi=300,facecolor='white')
base=fig.add_axes([0,0,1,1]);base.set(xlim=(0,WIDTH),ylim=(HEIGHT,0));base.axis('off')


def track(path,use):
    path=Path(path)
    SOURCE[path.relative_to(ROOT).as_posix()]={'sha256':sha256(path.read_bytes()).hexdigest(),'use':use}
    return path


def read(path,use,**kw):
    return pd.read_csv(track(path,use),sep='\t',**kw)


def text(x,y,value,size=6.5,color=INK,weight='normal',ha='left',**kw):
    label=base.text(x,y,value,fontsize=size,color=color,fontweight=weight,ha=ha,va='center',**kw)
    TEXT.append(label)
    return label


def heading(letter,title,x,y):
    text(x,y,letter,size=8,weight='bold')
    text(x+4,y,title,size=7,weight='bold')


def axes(box):
    x,y,w,h=box
    ax=fig.add_axes([x/WIDTH,1-(y+h)/HEIGHT,w/WIDTH,h/HEIGHT])
    ax.spines[['top','right']].set_visible(False)
    ax.spines[['bottom','left']].set_linewidth(.55)
    ax.spines[['bottom','left']].set_color(MUTED)
    ax.tick_params(labelsize=6.5,length=2.2,pad=2,width=.55,color=MUTED,labelcolor=INK)
    AXES.append(ax)
    return ax


def approved_schematic():
    source_root=E.parse(str(track(ROOT/'Figure1_NoFrames_20261101/Figure1.svg','a approved conceptual vector artwork'))).getroot()
    final=E.parse(str(OUT/'Figure3.svg'))
    ns='http://www.w3.org/2000/svg'
    tag=lambda name:f'{{{ns}}}{name}'
    definitions=E.SubElement(final.getroot(),tag('defs'))
    master=E.SubElement(definitions,tag('g'),id='approved_master')
    ids={node.get('id'):'approved_'+node.get('id') for node in source_root.iter() if node.get('id')}
    for node in source_root.iter():
        for key,value in list(node.attrib.items()):
            if key=='id':
                node.set(key,ids[value])
            else:
                value=re.sub(r'url\(#([^)]*)\)',lambda m:f'url(#{ids.get(m[1],m[1])})',value)
                if value.startswith('#') and value[1:] in ids:
                    value='#'+ids[value[1:]]
                node.set(key,value)
    for node in source_root:
        master.append(copy.deepcopy(node))
    pt=72/25.4
    left,top,w,h=25,162,176,100
    x,y,width=5,20.5,58.5
    crop=E.SubElement(final.getroot(),tag('svg'),id='concept_schematic',x=str(x*pt),y=str(y*pt),
                      width=str(width*pt),height=str(width*h/w*pt),viewBox=f'{left} {top} {w} {h}',overflow='hidden')
    E.SubElement(crop,tag('use'),{'{http://www.w3.org/1999/xlink}href':'#approved_master'})
    final.write(str(OUT/'Figure3.svg'),encoding='utf-8',xml_declaration=True)

    source=PdfReader(track(ROOT/'Figure1_NoFrames_20261101/Figure1.pdf','a corresponding vector PDF'))
    page=PdfReader(OUT/'Figure3.pdf').pages[0]
    clipped=copy.copy(source.pages[0])
    source_height=float(clipped.mediabox.height)
    clipped.mediabox=RectangleObject([left,source_height-top-h,left+w,source_height-top])
    clipped.cropbox=copy.copy(clipped.mediabox)
    scale=width*pt/w
    tx=x*pt-scale*left
    ty=(HEIGHT-y-width*h/w)*pt-scale*(source_height-top-h)
    page.merge_transformed_page(clipped,Transformation().scale(scale).translate(tx,ty),over=True)
    writer=PdfWriter();writer.add_page(page)
    buffer=BytesIO();writer.write(buffer)
    (OUT/'Figure3.pdf').write_bytes(buffer.getvalue())


def panel_a():
    heading('a','Prespecified biological programs',4,4.5)
    text(8,11,'Frozen invariant residual space · d = 8',color=MUTED)
    text(8,59.0,'Conceptual schematic',color=MUTED)
    text(8,64.3,'Directions in frozen 201-gene space',color=MUTED)


def panel_b(embedding,summary,nulls):
    heading('b','Six programs exceed matched nulls',73,4.5)
    text(77,11,'1,000 matched directions per program · P = 0.001 each',color=MUTED)
    base.add_patch(Rectangle((77,15.1),3.8,1.7,facecolor=to_rgba(COLOR['VASCULAR'],.16),edgecolor=COLOR['VASCULAR'],lw=.5))
    text(82,16,'Matched null',size=6.5)
    base.plot([112,117],[16,16],color=MUTED,lw=.9,ls=(0,(2,1.5)))
    text(118.3,16,'q99')
    base.scatter([141],[16],s=17,color=COLOR['VASCULAR'])
    text(143.2,16,'Observed')
    ax=axes((94,21,79.5,43.3))
    common_bins=np.linspace(0,.25,51)
    centers=(common_bins[:-1]+common_bins[1:])/2
    exported=[]
    for row,name in enumerate(MECH):
        values=nulls[name]
        y=5-row
        histogram,_=np.histogram(values,bins=common_bins)
        assert histogram.sum()==len(values)==1000
        height=histogram/histogram.max()*.32
        ax.fill_between(centers,y-height,y+height,step='mid',facecolor=to_rgba(COLOR[name],.18),edgecolor=COLOR[name],lw=.65,zorder=2)
        q99=float(summary.loc[name,'null_q99'])
        observed=float(summary.loc[name,'E_observed'])
        ax.hlines(y,q99,observed,color=COLOR[name],lw=.65,alpha=.55,zorder=1)
        ax.vlines(q99,y-.32,y+.32,color=MUTED,lw=.85,ls=(0,(2,1.5)),zorder=3)
        ax.scatter([observed],[y],s=24,color=COLOR[name],edgecolors='white',linewidths=.55,zorder=4)
        label=ax.text(observed+.018,y,f'{observed:.3f}',fontsize=6.5,va='center',color=INK)
        TEXT.append(label)
        exported.extend({'program':name,'bin_left':lo,'bin_right':hi,'count':int(n)}
                         for lo,hi,n in zip(common_bins[:-1],common_bins[1:],histogram))
    ax.set(xlim=(0,.72),ylim=(-.58,5.58),xticks=[0,.2,.4,.6],yticks=np.arange(6)[::-1],yticklabels=MECH)
    ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0,pad=5)
    for label,name in zip(ax.get_yticklabels(),MECH):
        label.set_color(COLOR[name])
        label.set_fontweight('bold')
    ax.set_xlabel('Embedding energy E',fontsize=6.5,labelpad=2)
    pd.DataFrame(exported).to_csv(OUT/'data/matched_histograms.tsv',sep='\t',index=False)


def panel_c(embedding):
    heading('c','Embedding across prespecified dimensions',4,77)
    text(8,82.2,'Primary d = 8 · sensitivities d = 7, 9',color=MUTED)
    ax=axes((17,88,61,31.5))
    ax.axvspan(7.91,8.09,color='#edf3f8',zorder=0)
    endpoints=[]
    for name,marker,style in zip(MECH,MARKERS,STYLES):
        rows=embedding.loc[embedding.mechanism.eq(name)].sort_values('d')
        ax.plot(rows.d,rows.E_observed,color=COLOR[name],marker=marker,ls=style,lw=1,
                ms=4.0,mec='white',mew=.4,zorder=3)
        endpoints.append((float(rows.E_observed.iloc[-1]),name))
    # Direct labels retain each measured endpoint and use leaders for close curves.
    previous=-np.inf
    for value,name in sorted(endpoints):
        label_y=max(value,previous+.058)
        previous=label_y
        ax.plot([9.04,9.24],[value,label_y],color=COLOR[name],lw=.55)
        label=ax.text(9.29,label_y,name,fontsize=6.5,color=COLOR[name],va='center')
        TEXT.append(label)
    ax.set(xlim=(6.87,9.98),ylim=(0,.76),xticks=[7,8,9],yticks=[0,.2,.4,.6])
    ax.set_xlabel('Residual dimensionality d',fontsize=6.5,labelpad=2)
    ax.set_ylabel('Embedding energy E',fontsize=6.5,labelpad=2)
    ax.spines['right'].set_visible(False)


def ordered_weights(genes):
    track(PROJECT/'02_freeze/anchored_mechanism_directions.rds','d unit-norm frozen d=8 projected program vectors')
    raw=read(OUT/'data/frozen_d8_gene_weights.tsv','d weights freshly exported from frozen RDS',index_col=0).loc[:,MECH]
    prior=read(ROOT/'Figure1_GLASS_20261111/data/frozen_d8_all_gene_weights.tsv','independent earlier export crosscheck',index_col=0).loc[raw.index,MECH]
    assert len(raw)==201 and np.allclose(raw,prior,atol=1e-14,rtol=0)
    assert np.allclose(np.square(raw).sum(axis=0),1)
    assert len(genes)==genes.gene.nunique()==161
    membership=genes.set_index('gene').direction
    order=list(genes.gene)+[gene for gene in raw.index if gene not in membership.index]
    assert len(order)==len(set(order))==201
    weights=raw.loc[order].copy()
    weights.insert(0,'input_program',[membership.get(gene,'OTHER') for gene in order])
    weights.to_csv(OUT/'data/all_genes_ordered_weights.tsv',sep='\t')
    return weights


def panel_d(weights):
    heading('d','Complete frozen gene weights',93,77)
    text(97,82.2,'All 201 genes · signed d = 8 weights',color=MUTED)
    x,y,width,height=101,94,76,23.4
    matrix=weights[MECH].to_numpy().T
    assert np.max(np.abs(matrix))<.35
    ax=axes((x,y,width,height))
    ax.pcolormesh(np.arange(202),np.arange(7),matrix,cmap='RdBu_r',norm=Normalize(-.35,.35),
                  shading='flat',antialiased=False,linewidth=0)
    ax.set(xlim=(0,201),ylim=(6,0));ax.axis('off')
    for i,name in enumerate(MECH):
        text(x-1.4,y+(i+.5)*height/6,['VAS','HYP','IMM','ECM','NEU','REA'][i],
             size=6.5,color=COLOR[name],weight='bold',ha='right')
    edge=0
    for name in MECH+['OTHER']:
        count=int(weights.input_program.eq(name).sum())
        left=x+edge*width/201
        span=count*width/201
        color=COLOR.get(name,'#a6aeb6')
        base.add_patch(Rectangle((left,91.0),span,1.2,facecolor=color,edgecolor='none'))
        group_label=dict(zip(MECH,['VAS','HYP','IMM','ECM','NEU','REA'])).get(name,'Other')
        text(left+span/2,88.7,group_label,size=6.5,color=color,weight='bold',ha='center')
        if edge:
            ax.axvline(edge,color='white',lw=.5)
        edge+=count
    assert edge==201
    bar=axes((119,120,39,1.4))
    bar.imshow(np.linspace(-.35,.35,256)[None,:],cmap='RdBu_r',norm=Normalize(-.35,.35),aspect='auto')
    bar.axis('off')
    for xx,label in [(119,'−0.35'),(138.5,'0'),(158,'+0.35')]:
        text(xx,124.1,label,size=6.5,ha='center')
    text(138.5,128,'Signed frozen gene weight',size=6.5,color=MUTED,ha='center')


def full_gene_heatmap(weights):
    full=plt.figure(figsize=(180/25.4,165/25.4),dpi=300,facecolor='white')
    canvas=full.add_axes([0,0,1,1]);canvas.set(xlim=(0,180),ylim=(165,0));canvas.axis('off')
    canvas.text(4,5,'Figure 3 · Complete 201-gene frozen weight matrix',fontsize=7,fontweight='bold',va='center',color=INK)
    canvas.text(4,10,'Signed d = 8 weights · outlined cells mark prespecified input genes',fontsize=6.5,va='center',color=MUTED)
    cmap=plt.get_cmap('RdBu_r');norm=Normalize(-.35,.35)
    short=['VAS','HYP','IMM','ECM','NEU','REA']
    for block in range(4):
        subset=weights.iloc[block*51:(block+1)*51]
        x=3+block*44
        for j,name in enumerate(MECH):
            canvas.text(x+17.8+(j+.5)*3.5,17.4,short[j],fontsize=6.5,color=COLOR[name],
                        fontweight='bold',ha='center',va='center',rotation=90)
        for i,(gene,row) in enumerate(subset.iterrows()):
            y=21+i*2.48
            canvas.text(x+16.8,y+1.24,gene,fontsize=6.5,ha='right',va='center',color=INK)
            for j,name in enumerate(MECH):
                canvas.add_patch(Rectangle((x+17.8+j*3.5,y),3.5,2.48,
                    facecolor=cmap(norm(row[name])),edgecolor='white',lw=.25))
                if row.input_program==name:
                    canvas.add_patch(Rectangle((x+17.8+j*3.5+.18,y+.18),3.14,2.12,
                                                facecolor='none',edgecolor=INK,lw=.48))
    bar=full.add_axes([.40,1-157.0/165,.20,1.4/165])
    bar.imshow(np.linspace(-.35,.35,256)[None,:],cmap=cmap,norm=norm,aspect='auto');bar.axis('off')
    for x,label in [(72,'−0.35'),(90,'0'),(108,'+0.35')]:
        canvas.text(x,160.5,label,fontsize=6.5,ha='center',va='center',color=INK)
    canvas.text(113,156.5,'Frozen gene weight',fontsize=6.5,va='center',color=MUTED)
    full.canvas.draw()
    renderer=full.canvas.get_renderer()
    names=[label.get_text() for label in canvas.texts if label.get_text() in weights.index]
    assert len(names)==len(set(names))==201
    for label in canvas.texts:
        box=label.get_window_extent(renderer)
        assert min(box.x0,box.y0)>=0 and box.x1<=full.bbox.width and box.y1<=full.bbox.height
    for first,second in combinations(canvas.texts,2):
        a,b=first.get_window_extent(renderer),second.get_window_extent(renderer)
        w=min(a.x1,b.x1)-max(a.x0,b.x0)
        h=min(a.y1,b.y1)-max(a.y0,b.y0)
        assert min(w,h)<.12*full.dpi/25.4,(first.get_text(),second.get_text())
    for ext in ['pdf','svg']:
        full.savefig(OUT/f'Figure3_AllGeneWeights.{ext}')
    plt.close(full)


def layout_check():
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    labels=list(TEXT)
    for ax in AXES:
        if not ax.axison:
            continue
        labels.extend(ax.get_xticklabels()+ax.get_yticklabels()+[ax.xaxis.label,ax.yaxis.label])
    labels=list(dict.fromkeys(obj for obj in labels if obj.get_visible() and obj.get_text()))
    boxes=[(obj.get_text(),obj.get_window_extent(renderer)) for obj in labels]
    issues=[]
    for value,box in boxes:
        if min(box.x0,box.y0)<0 or box.x1>fig.bbox.width or box.y1>fig.bbox.height:
            issues.append({'text':value,'issue':'outside canvas'})
    for (left,a),(right,b) in combinations(boxes,2):
        width=min(a.x1,b.x1)-max(a.x0,b.x0)
        height=min(a.y1,b.y1)-max(a.y0,b.y0)
        if min(width,height)>.12*fig.dpi/25.4:
            issues.append({'text':[left,right],'issue':'overlapping labels'})
    return issues,len(boxes)


def main():
    (OUT/'data').mkdir(exist_ok=True)
    embedding=read(PROJECT/'05_discovery_embedding/mechanism_embedding_observed.tsv','c all 18 frozen energies')
    summary=read(PROJECT/'15_tables/Table3_mechanism_embedding_and_nulls.tsv','b matched q99 and empirical tests',index_col=0).loc[MECH]
    genes=read(PROJECT/'15_tables/Table2_mechanism_gene_sets.tsv','d prespecified genes and source order')
    gates=read(PROJECT/'15_tables/Table12_decision_gates.tsv','embedding decision and dimension sensitivity')
    track(PROJECT/'00_config/paper2_constants.yml','c primary d=8 and sensitivity d=7,9; k is a separate graph parameter')
    track(PROJECT/'R/04_embedding_and_nulls.R','c source range and primary d=8 null implementation')
    assert len(embedding)==18 and set(embedding.d)=={7,8,9}
    assert 'stable d7/d9: TRUE' in gates.loc[gates.gate.eq('A_embedding'),'detail'].iat[0]
    d8=embedding.loc[embedding.d.eq(8)].set_index('mechanism').loc[MECH]
    assert np.allclose(d8.E_observed,summary.E_observed)
    nulls={}
    for name in MECH:
        samples=read(PROJECT/f'13_nulls/mechanism_embedding_null_{name}.tsv','b exact stored null values')
        values=samples.E.to_numpy()
        assert len(values)==1000 and np.isfinite(values).all()
        assert np.isclose(np.quantile(values,.99),summary.loc[name,'null_q99'])
        assert np.isclose((1+(values>=d8.loc[name,'E_observed']).sum())/1001,summary.loc[name,'empirical_P'])
        nulls[name]=values
    for frame,filename in [(embedding,'embedding_all_dimensions.tsv'),(summary,'matched_null_summary.tsv'),(genes,'program_genes.tsv')]:
        frame.to_csv(OUT/'data'/filename,sep='\t',index=filename=='matched_null_summary.tsv')
    pd.concat([pd.DataFrame({'program':name,'replicate':range(1,1001),'E':values})
               for name,values in nulls.items()],ignore_index=True).to_csv(OUT/'data/matched_null_values.tsv',sep='\t',index=False)
    weights=ordered_weights(genes)
    panel_a();panel_b(embedding,summary,nulls);panel_c(embedding);panel_d(weights)
    issues,checked=layout_check()
    assert not issues,issues
    fig.savefig(OUT/'Figure3.svg');fig.savefig(OUT/'Figure3.pdf')
    approved_schematic()
    full_gene_heatmap(weights)
    poppler="pdftoppm"
    for stem in ['Figure3','Figure3_AllGeneWeights']:
        for dpi,suffix in [(600,''),(150,'_preview')]:
            subprocess.run([str(poppler),'-singlefile','-png','-r',str(dpi),str(OUT/f'{stem}.pdf'),str(OUT/f'{stem}{suffix}')],
                           check=True,capture_output=True)
    png=Image.open(OUT/'Figure3.png')
    assert png.size==(4252,3071) and all(abs(d-600)<.02 for d in png.info['dpi'])
    audit={'page_mm':[WIDTH,HEIGHT],'pixels_600dpi':list(png.size),'font_pt':{'panel_letters':8,'regular':[6.5,7]},
           'text_objects_checked':checked,'layout_issues':issues,'null_values':sum(map(len,nulls.values())),
           'energies':len(embedding),'null_visualization':'empirical histograms, equal peak height per program',
           'weight_matrix_genes':len(weights),'input_genes':len(genes),'weight_range':[-.35,.35],
           'dimension_scope':'primary d=8, prespecified sensitivity d=7 and 9; calibrated null only for d=8',
           'conceptual_panel':'a, approved vector curve and manual directions',
           'd8_energy':d8.E_observed.to_dict()}
    (OUT/'DATA_REGISTRY.json').write_text(json.dumps(SOURCE,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    (OUT/'TECHNICAL_AUDIT.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    (OUT/'PALETTE.json').write_text(json.dumps(COLOR,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(audit,ensure_ascii=False,indent=2))


if __name__=='__main__':
    main()
