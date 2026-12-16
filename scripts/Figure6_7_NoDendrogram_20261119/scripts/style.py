from pathlib import Path
import json,hashlib,shutil
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm,to_rgb,to_rgba
from matplotlib.patches import Rectangle,PathPatch,Ellipse,FancyArrowPatch
from matplotlib.path import Path as MP
from PIL import Image

OUT=Path(__file__).resolve().parents[1];ROOT=OUT.parent
MASTER=ROOT/'Paper2_Submission_Master_20261112'
FD=MASTER/'Reproducibility_Review_20261116/figure_data'
P=['VASCULAR','HYPOXIA','IMMUNE','ECM','NEURAL','REACTIVE'];SHORT=['VAS','HYP','IMM','ECM','NEU','REA']
COLORS=dict(zip(P,['#1960bd','#e99d00','#168739','#6e7479','#6332a5','#07939a']))
POS='#b2182b';NEG='#2166ac';TEAL='#07939a';INK='#14171b';MUTED='#56616d';LIGHT='#d9dde3'
COHORT={'GSE339484':NEG,'GLASS':'#9b4e24','A':NEG,'B':TEAL}
CMAP=LinearSegmentedColormap.from_list('manuscript_signed',[NEG,'#ffffff',POS],N=257)
plt.rcParams.update({'font.family':'Arial','font.size':6.5,'axes.labelsize':6.3,'xtick.labelsize':6,
 'ytick.labelsize':6,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.55,
 'text.color':INK,'axes.labelcolor':INK,'xtick.color':INK,'ytick.color':INK,
 'pdf.fonttype':42,'svg.fonttype':'none','hatch.linewidth':.4,'path.simplify':False})

class Figure:
 def __init__(self,n,height,layout_height=None):
  self.n=n;self.W=180;self.H=height;self.LH=layout_height or height;self.fig=plt.figure(figsize=(180/25.4,height/25.4));self.registry=[];self.cells=[];self.checks={}
  self.data=OUT/'SourceData'/f'Figure{n}';self.data.mkdir(parents=True,exist_ok=True)
 def read(self,path,panel,quantity,index_col=None,name=None):
  path=Path(path);key=name or path.name;shutil.copy2(path,self.data/key)
  self.registry.append(dict(panel=panel,quantity=quantity,source=str(path),sha256=hashlib.sha256(path.read_bytes()).hexdigest(),copied_as=key))
  return pd.read_csv(path,sep='\t',index_col=index_col)
 def ax(self,x,y,w,h):return self.fig.add_axes([x/180,y/self.LH,w/180,h/self.LH])
 def text(self,x,y,s,size=6.5,**kw):return self.fig.text(x/180,y/self.LH,s,fontsize=size,**kw)
 def head(self,x,y,letter,s):self.text(x,y,letter,8,fontweight='bold');self.text(x+4.5,y,s,7,fontweight='bold')
 def key(self,x,y,label,color,hatch=None,size=6):
  self.fig.add_artist(Rectangle((x/180,y/self.H),2.1/180,1.5/self.H,transform=self.fig.transFigure,facecolor=color,edgecolor='white',lw=.2,hatch=hatch));self.text(x+3,y+.1,label,size,va='bottom')
 def markerkey(self,x,y,label,color,marker,open=False,size=6):
  self.fig.add_artist(plt.Line2D([x/180],[y/self.LH],transform=self.fig.transFigure,marker=marker,markersize=3.4,markerfacecolor='white' if open else color,markeredgecolor=color,lw=0));self.text(x+2.5,y-.6,label,size)
 def colorbar(self,mappable,x,y,w,label,ticks=None,extend='neither',labelsize=6):
  cb=self.fig.colorbar(mappable,cax=self.ax(x,y,w,1.6),orientation='horizontal',ticks=ticks,extend=extend)
  cb.solids.set_rasterized(False);cb.ax.tick_params(length=1.6,pad=1,labelsize=5.8);cb.set_label(label,fontsize=labelsize,labelpad=2);return cb
 def swatches(self,ax,where='top'):
  for j,m in enumerate(P):ax.plot(j+.5,-.5 if where=='top' else 6.5,'s',color=COLORS[m],markersize=2.8,clip_on=False)
 def cellink(self,value,limit):
  rgb=np.array(CMAP(TwoSlopeNorm(vmin=-limit,vcenter=0,vmax=limit)(value))[:3]);lin=np.where(rgb<=.04045,rgb/12.92,((rgb+.055)/1.055)**2.4);lum=float(lin@[.2126,.7152,.0722]);b=(lum+.05)/.05;w=1.05/(lum+.05);self.cells.append(max(b,w));return 'white' if w>b else INK
 def finish(self):
  if self.n=='6_7_Merged':
   for t in self.fig.findobj(plt.Text):
    is_panel=t.get_text() in list('abcdefgh') and t.get_fontweight()=='bold'
    t.set_fontsize(8 if is_panel else min(7,max(6.25,t.get_fontsize())))
    if t.get_color()!='white':t.set_color(INK)
   for ax in self.fig.axes:
    ax.xaxis.label.set_fontsize(6.5);ax.yaxis.label.set_fontsize(6.5)
    ax.tick_params(axis='both',labelsize=6)
  self.fig.canvas.draw();renderer=self.fig.canvas.get_renderer();outside=[];boxes=[]
  for t in self.fig.findobj(plt.Text):
   if t.get_visible() and t.get_text():
    b=t.get_window_extent(renderer)
    if b.x0<-.5 or b.y0<-.5 or b.x1>self.fig.bbox.width+.5 or b.y1>self.fig.bbox.height+.5:outside.append(t.get_text())
    boxes.append((t.get_text(),b))
  overlaps=[]
  for i,(s,a) in enumerate(boxes):
   for t,b in boxes[i+1:]:
    if min(a.x1,b.x1)-max(a.x0,b.x0)>1 and min(a.y1,b.y1)-max(a.y0,b.y0)>1:overlaps.append([s,t])
  for ext in ['pdf','svg','png']:self.fig.savefig(OUT/f'Figure{self.n}.{ext}',dpi=600)
  plt.close(self.fig);preview=Image.open(OUT/f'Figure{self.n}.png');preview.resize((1400,round(preview.height*1400/preview.width))).save(OUT/'preview'/f'Figure{self.n}_preview.png')
  report=dict(figure=self.n,size_mm=[180,self.H],outside_canvas=outside,text_intersections_to_review=overlaps,minimum_numeric_cell_contrast=min(self.cells) if self.cells else None,**self.checks)
  (OUT/'audit'/f'Figure{self.n}_render.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
  (OUT/'audit'/f'Figure{self.n}_registry.json').write_text(json.dumps(self.registry,indent=2),encoding='utf-8');print(json.dumps(report))
  return report

for folder in ['preview','audit','SourceData']:(OUT/folder).mkdir(exist_ok=True)
(OUT/'palette_tokens.json').write_text(json.dumps(dict(programs=COLORS,positive=POS,negative=NEG,cohorts=COHORT,text=INK,secondary=MUTED,null_fill=to_rgba(NEG,.13),font='Arial',width_mm=180),indent=2),encoding='utf-8')
