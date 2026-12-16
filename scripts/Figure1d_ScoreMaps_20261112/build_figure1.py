from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import json

import numpy as np
import pandas as pd
from matplotlib.colors import to_rgb
from matplotlib.patches import FancyArrowPatch, Rectangle
from scipy.spatial import cKDTree
from lxml import etree as E
from PIL import Image

here=Path(__file__).resolve().parent
project=here.parent
master=here.parents[2]
base=project/'Paper2_Figure1-2_Merged_LargerType_20261111/build_merged.py'
spec=spec_from_file_location('baseline_figure1',base)
builder=module_from_spec(spec)
spec.loader.exec_module(builder)
builder.OUT=here
builder.TITLE='Figure1'
records=pd.read_csv(here/'data/sections.tsv',sep='\t')
audit=[]
z_max=2.5

def workflow(fig, counts):
    fig.heading('d','Sequential spatial validation',70,55.8)
    fig.label(177,57.05,'Frozen d = 8 scores',size=6.5,ha='right',color=fig.MUTED)
    centers=[83.8,109.2,134.6,160.0]
    stages={'discovery':'Discovery','A':'Validation A','OCT':'OCT validation','FFPE':'FFPE sensitivity'}
    for rec,x in zip(records.itertuples(index=False),centers):
        n=counts[rec.stage]
        fig.label(x,63.0,stages[rec.stage],size=6.6,weight='bold',ha='center')
        fig.label(x,67.2,rec.series,size=6.5,ha='center')
        table=builder.track(here/f'data/{rec.stage}_d8_spot_scores.tsv','d measured barcodes, coordinates and frozen spot scores')
        spots=pd.read_csv(table,sep='\t')
        assert len(spots)==rec.n_spots and spots.barcode.is_unique and spots.in_tissue.eq(1).all()
        coord=spots[['pxl_col','pxl_row']].to_numpy(dtype=float)
        scores=spots[fig.MECH].to_numpy()
        assert np.isfinite(coord).all() and np.isfinite(scores).all()
        sd=scores.std(axis=0,ddof=1)
        assert (sd>0).all()
        z=(scores-scores.mean(axis=0))/sd
        winner=z.argmax(axis=1)
        strength=z.max(axis=1)
        positive=strength>0
        names=np.array(fig.MECH)
        winner_label=np.where(positive,names[winner],'NO_POSITIVE')
        palette=np.array([to_rgb(fig.COLOR[name]) for name in fig.MECH])
        intensity=.27+.73*np.clip(strength,0,z_max)/z_max
        rgb=1-intensity[:,None]*(1-palette[winner])
        rgb[~positive]=to_rgb('#e5e7eb')
        assigned={m:int((winner_label==m).sum()) for m in [*fig.MECH,'NO_POSITIVE']}
        assert sum(assigned.values())==len(spots) and all(assigned[m]>0 for m in fig.MECH)
        display=spots[['barcode','pxl_col','pxl_row']].copy()
        for k,m in enumerate(fig.MECH):display[f'{m}_within_section_z']=z[:,k]
        display['dominant_program']=winner_label
        display['dominant_z']=strength
        display.to_csv(here/f'data/{rec.stage}_display_assignments.tsv',sep='\t',index=False)
        side=19.3
        center=(coord.max(axis=0)+coord.min(axis=0))/2
        span=float(np.ptp(coord,axis=0).max())
        pitch=float(np.median(cKDTree(coord).query(coord,k=2)[0][:,1]))
        half=span/2+pitch*.65
        diameter=.97*pitch/(2*half)*side*72/25.4
        ax=fig.axes_for((x-side/2,69.2,side,side))
        ax.scatter(coord[:,0],coord[:,1],c=rgb,s=diameter**2,linewidths=0,marker='o',antialiased=True)
        ax.set_xlim(center[0]-half,center[0]+half)
        ax.set_ylim(center[1]+half,center[1]-half)
        ax.set_aspect('equal')
        fig.label(x,90.5,rec.sample,size=6.5,ha='center')
        fig.label(x,94.25,f'{n["patients"]} patients · {n["sections"]} sections',size=6.5,color=fig.MUTED,ha='center')
        audit.append({'role':rec.stage,'series':rec.series,'section':rec.sample,'gsm':rec.gsm,
                      'measured_spots':len(spots),'programs':len(fig.MECH),'genes':rec.n_genes,
                      'dominant_program_counts':assigned,'intensity_saturation_z':z_max,
                      'score_source':rec.source_rds,'tsv_sha256':sha256(table.read_bytes()).hexdigest()})
    for i,(left,right) in enumerate(zip(centers,centers[1:])):
        fig.base.add_patch(FancyArrowPatch((left+9.9,78.85),(right-9.9,78.85),arrowstyle='-|>',linewidth=.72,
            mutation_scale=7,color='#4e697b',linestyle=(0,(2,1.8)) if i==2 else '-',shrinkA=0,shrinkB=0))
    for x,name,abbrev in zip([70.3,83.2,97,111.1,124.9,138.5],fig.MECH,fig.SHORT):
        fig.base.add_patch(Rectangle((x,99.35),1.12,1.12,facecolor=fig.COLOR[name],edgecolor='none'))
        fig.label(x+1.9,99.9,abbrev,size=6.5)
    fig.base.add_patch(Rectangle((151.3,99.35),1.12,1.12,facecolor='#e5e7eb',edgecolor='none'))
    fig.label(153.2,99.9,'No positive score',size=6.5,color=fig.MUTED)
    fig.label(70.3,104.1,'Color: top positive program · shade: within-section z',size=6.5,color=fig.MUTED)

builder.workflow=workflow
builder.main()
svg=E.parse(str(here/'Figure1.svg'))
svg.getroot().set('width','180mm');svg.getroot().set('height','170mm')
svg.write(str(here/'Figure1.svg'),encoding='utf-8',xml_declaration=True)
baseline=master/'QA/Figure1d_ScoreMaps_Release/predecessor/Figure1.png'
if not baseline.is_file():baseline=master/'Figures/Main/Figure1.png'
old=Image.open(baseline).convert('RGB')
new=Image.open(here/'Figure1.png').convert('RGB')
assert old.size==new.size==(4252,4016)
difference=np.any(np.asarray(old)!=np.asarray(new),axis=2)
ys,xs=np.where(difference)
factor=600/25.4
bounds=[round(v/factor,2) for v in (int(xs.min()),int(ys.min()),int(xs.max()+1),int(ys.max()+1))]
assert bounds[0]>=69 and bounds[1]>=53 and bounds[2]<=178 and bounds[3]<=107.5,bounds
new.crop(tuple(round(v*factor) for v in (69,53,178,107.5))).save(here/'Figure1d_preview.png')
(here/'PANEL_D_AUDIT.json').write_text(json.dumps({'maps':len(audit),'sections':audit,
    'canvas_mm':[180,170],'changed_bbox_mm':bounds,'other_panels_pixel_identical':True,
    'mapping':'Six standardized spot scores compete for dominant positive program. Intensity saturates at z=2.5.',
    'histology_background':'none'},indent=2),encoding='utf-8')
print(json.dumps({'changed_bbox_mm':bounds,'maps':4,'spots':int(records.n_spots.sum()),
                  'dominant_counts':{r['section']:r['dominant_program_counts'] for r in audit}}))
