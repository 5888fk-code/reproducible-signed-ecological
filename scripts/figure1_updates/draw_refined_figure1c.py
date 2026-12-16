from pathlib import Path
from lxml import etree as E
from math import hypot
from hashlib import sha256
import json

OUT=Path(__file__).resolve().parent
old=OUT.parent/'Paper2_Archive_20261120/Versions/20261120_MethodsClarified/Figures/Main/Figure1.svg'
tree=E.parse(old)
root=tree.getroot()
SV='http://www.w3.org/2000/svg'
q=lambda name:f'{{{SV}}}{name}'
def add(parent,tag,text=None,**attrs):
    node=E.SubElement(parent,q(tag),{k.replace('_','-'):str(v) for k,v in attrs.items()})
    node.text=text
    return node
def byid(id_):
    items=root.xpath('//*[@id=$id]',id=id_)
    assert len(items)==1,id_
    return items[0]
# Replace the restored raster-backed panel only. The original headings and equation remain.
root.remove(byid('restored_panel_c'))
original_defs=byid('approved_figure_master').getparent()
assert len(original_defs)==1
root.remove(original_defs)
opts=add(root,'defs',id='residual_plane_defs')
silhouette=("M 37.4,245.6 C 40.0,235.1 50.4,230.8 57.6,223.8 "
            "C 68.6,213.0 80.8,212.0 96.6,212.6 C 114.7,213.5 128.4,209.7 144.4,211.3 "
            "C 159.1,212.9 168.1,219.8 168.0,231.7 C 167.9,245.8 157.1,252.7 144.0,253.0 "
            "C 126.2,253.1 117.1,262.1 100.5,264.4 C 83.4,266.7 64.2,263.5 50.8,259.4 "
            "C 41.4,256.5 35.5,252.8 37.4,245.6 Z")
clip=add(opts,'clipPath',id='residual_plane_clip')
add(clip,'path',d=silhouette)
def gradient(id_,tag,attrs,stops):
    node=add(opts,tag,id=id_,**attrs)
    for o,c,a in stops:
        add(node,'stop',offset=o,stop_color=c,stop_opacity=a)
gradient('residual_top','linearGradient',dict(x1='14%',y1='5%',x2='80%',y2='94%'),
         [('0%','#f4f8fb',.66),('40%','#f7f9fb',.94),('66%','#e9f0f6',.84),('100%','#cddde9',.70)])
gradient('residual_edge','linearGradient',dict(x1='12%',y1='15%',x2='78%',y2='95%'),
         [('0%','#e6eef4',.53),('68%','#a6bace',.50),('100%','#bacddd',.44)])
gradient('residual_glaze','radialGradient',dict(cx='61%',cy='35%',r='69%'),
         [('0%','#ffffff',.75),('52%','#fbfcfd',.38),('100%','#d1e0eb',.10)])
gradient('residual_fold','linearGradient',dict(x1='10%',y1='12%',x2='82%',y2='94%'),
         [('0%','#ffffff',.06),('49%','#d4e2ef',.48),('100%','#f3f8fb',.08)])
gradient('residual_lip','linearGradient',dict(x1='23%',y1='0%',x2='69%',y2='100%'),
         [('0%','#f2f7fb',0),('48%','#d7e5ef',.30),('100%','#9eb8ce',.45)])

g=add(root,'g',id='residual_plane_illustration',aria_label='Conceptual schematic of the six projected program directions')
add(g,'path',d=silhouette,fill='url(#residual_lip)',stroke='none',transform='translate(.25 1.32)')
add(g,'path',d=silhouette,fill='url(#residual_top)',stroke='url(#residual_edge)',stroke_width='.72')
surface=add(g,'g',clip_path='url(#residual_plane_clip)')
add(surface,'path',d=silhouette,fill='url(#residual_glaze)')
ribbons=[
 "M 34,251 C 56,249 66,227 87,224 C 111,221 125,204 156,214 C 169,219 171,230 163,238 C 151,251 133,246 116,253 C 96,261 61,263 40,258 C 49,260 56,253 52,252 C 45,252 39,253 34,251 Z",
 "M 124,214 C 112,220 105,229 91,233 C 75,237 60,243 61,251 C 62,260 84,262 107,256 C 130,248 151,246 163,235 C 148,245 133,243 119,248 C 101,254 78,255 76,250 C 74,243 102,238 111,229 C 115,225 119,218 124,214 Z",
 "M 38,247 C 45,237 55,239 69,227 C 79,217 92,213 104,215 C 93,216 83,221 73,230 C 56,240 50,241 47,249 C 47,253 51,256 56,259 C 43,256 36,251 38,247 Z",
 "M 160,222 C 167,233 155,241 141,246 C 123,251 113,257 101,259 C 119,257 128,255 143,255 C 157,254 165,248 168,238 C 170,231 166,225 160,222 Z",
]
for i,path in enumerate(ribbons):
    add(surface,'path',d=path,fill='url(#residual_fold)',opacity=['.78','.68','.67','.72'][i])
contours=[
 "M 41,250 C 53,256 65,248 77,241 C 92,232 110,233 121,223 C 131,214 148,214 159,222",
 "M 46,257 C 62,258 73,251 85,245 C 100,238 117,237 128,228 C 139,219 155,219 163,228",
 "M 61,260 C 82,261 91,252 105,247 C 122,241 143,238 154,230",
 "M 74,262 C 92,263 111,254 127,248 C 141,243 153,241 160,235",
 "M 125,253 C 140,248 164,242 165,232",
 "M 39,244 C 46,234 59,234 68,225 C 77,217 93,216 105,216",
]
for i,path in enumerate(contours):
    add(surface,'path',d=path,fill='none',stroke=('#9ab1c6' if i%2 else '#a9c0d4'),
        stroke_width=.52,stroke_opacity=.15 if i in (0,4) else .19,stroke_linecap='round')
add(surface,'path',d="M 56,232 C 73,214 85,214 105,215 C 126,215 143,209 156,216",
    fill='none',stroke='#ffffff',stroke_width='1.05',stroke_opacity='.72')
add(g,'path',d="M 39,250 C 45,256 56,258 68,260 C 83,263 94,266 108,262 C 125,257 129,252 145,251 C 155,250 163,247 165,240",
    fill='none',stroke='#b3c7d9',stroke_width='.55',stroke_opacity='.55')

cx,cy=90.4,240.5
def arrow(x,y,color,weight,tip,spread):
    k=hypot(x-cx,y-cy)
    ux,uy=(x-cx)/k,(y-cy)/k
    bx,by=x-ux*tip,y-uy*tip
    add(g,'line',x1=cx,y1=cy,x2=round(bx+.7*ux,3),y2=round(by+.7*uy,3),
        stroke=color,stroke_width=weight,stroke_linecap='round')
    polygon=f'{x},{y} {bx-uy*spread:.3f},{by+ux*spread:.3f} {bx+uy*spread:.3f},{by-ux*spread:.3f} Z'
    add(g,'path',d='M '+polygon,fill=color,stroke=color,stroke_width=.48,stroke_linejoin='round')
axis='#1b2228'
for end in [(90.4,199.2),(147.5,248.8),(53.5,270.2)]:
    arrow(*end,axis,.77,3.65,1.52)
for i,x,y in [(3,91.5,195.9),(1,150.2,252.1),(2,48.9,273.2)]:
    t=add(g,'text','z',x=x,y=y,fill=axis,font_family='Arial',font_style='italic',font_size=6.5)
    add(t,'tspan',str(i),font_style='normal',font_size=4.85,baseline_shift='sub')
programs=[
    ('NEURAL',44.8,208.4,'#6332a5',41.7,206.6,'end'),
    ('VASCULAR',116.4,206.3,'#1960bd',119.2,203.2,'start'),
    ('HYPOXIA',128.3,220.9,'#e99d00',131.0,219.4,'start'),
    ('IMMUNE',134.7,237.2,'#168739',138.0,238.4,'start'),
    ('ECM',69.9,271.6,'#6e7479',78.1,277.1,'start'),
    ('REACTIVE',124.7,270.7,'#07939a',128.6,271.9,'start'),
]
for label,x,y,col,lx,ly,anchor in programs:
    arrow(x,y,col,1.78,5.35,2.3)
    add(g,'text',label,x=lx,y=ly,fill=col,text_anchor=anchor,font_family='Arial',
        font_weight=700,font_size=6.55)

assert not root.xpath("//*[starts-with(@id,'approved_master_')]")
layer=E.tostring(root,encoding='unicode')
(OUT/'Figure1_Refined_1c_Preview.svg').write_bytes(E.tostring(root,encoding='UTF-8',xml_declaration=True,standalone=True))
html='<!doctype html><meta charset="utf-8"><style>@page{size:180mm 170mm;margin:0}html,body{margin:0;padding:0}svg{display:block}</style>'+layer
(OUT/'QA/Figure1_print.html').write_text(html,encoding='utf-8')
(OUT/'QA/preview_provenance.json').write_text(json.dumps({
    'archive_sha256':sha256(old.read_bytes()).hexdigest(),
    'edited_panel':'c','geometry':'SVG paths, transparent gradients and vector arrows with author program colors',
    'outside_panel_changed':False,'imported_old_panel_artwork':False,
},indent=2),encoding='utf-8')

