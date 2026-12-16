from pathlib import Path
import base64,json,re
import numpy as np
from matplotlib import font_manager
from matplotlib.font_manager import FontProperties
from matplotlib.colors import to_rgb
from matplotlib.patches import Rectangle
from fontTools.ttLib import TTFont
from fontTools.ttLib.tables._c_m_a_p import CmapSubtable
from fontTools import subset
from lxml import etree

def make_symbol(out):
    assets=out/'assets';assets.mkdir(exist_ok=True)
    source=Path(font_manager.findfont(FontProperties(family='Symbol'),fallback_to_default=False))
    font=TTFont(source)
    glyph=next(t.cmap[0xf072] for t in font['cmap'].tables if 0xf072 in t.cmap)
    table=CmapSubtable.newSubtable(4);table.platformID=3;table.platEncID=1;table.language=0;table.cmap={0x03c1:glyph}
    font['cmap'].tables=[table]
    options=subset.Options();options.name_IDs=['*'];options.name_legacy=True;options.name_languages=['*']
    sub=subset.Subsetter(options=options);sub.populate(unicodes=[0x03c1]);sub.subset(font)
    target=assets/'Symbol-rho-unicode.ttf';font.save(target)
    return source,target

def apply_typography(a,out):
    source,target=make_symbol(out)
    a.fig.canvas.draw();renderer=a.fig.canvas.get_renderer();inv=a.base.transData.inverted()
    rho_changes=[]
    for label in list(a.TEXT):
        if 'ρ' not in label.get_text():continue
        full=label.get_text();prefix,suffix=full.split('ρ');fp=label.get_fontproperties().copy()
        _,layout,_=label._get_layout(renderer)
        anchor=label.get_transform().transform(label.get_position())
        baseline=np.asarray(anchor+np.array(layout[0][2:])).reshape(2)
        prefix_w=renderer.get_text_width_height_descent(prefix,fp,False)[0]
        prefix_rho_w=renderer.get_text_width_height_descent(prefix+'ρ',fp,False)[0]
        symbol=FontProperties(family='Symbol',fname=str(target),size=fp.get_size_in_points())
        symbol_w=renderer.get_text_width_height_descent('ρ',symbol,False)[0]
        pieces=[(prefix,fp,baseline),( 'ρ',symbol,baseline+np.array([prefix_w+(prefix_rho_w-prefix_w-symbol_w)/2,0])),(suffix,fp,baseline+np.array([prefix_rho_w,0]))]
        a.TEXT.remove(label);label.remove()
        for value,prop,position in pieces:
            x,y=inv.transform(np.asarray(position).reshape(2))
            t=a.base.text(x,y,value,fontproperties=prop,color=a.INK,ha='left',va='baseline')
            a.TEXT.append(t)
        rho_changes.append({'original_title':full,'symbol_family':symbol.get_name(),'symbol_pt':symbol.get_size_in_points(),'baseline_preserved':True,'surrounding_Arial_advances_preserved':True})
    a.fig.canvas.draw();renderer=a.fig.canvas.get_renderer()
    labels=list(a.TEXT)
    patient_axis=next(ax for ax in a.AXES if ax.get_ylabel()=="Moran's I")
    dimension_axis=next(ax for ax in a.AXES if ax.get_ylabel()=='Energy E')
    patient_ticks=set(patient_axis.get_xticklabels())
    for ax in a.AXES:labels.extend(ax.get_xticklabels()+ax.get_yticklabels()+[ax.xaxis.label,ax.yaxis.label])
    palette=[*a.COLOR.values(),'#c23883'];keys=[]
    for text in dict.fromkeys(labels):
        if not text.get_visible() or not text.get_text():continue
        rgb=np.array(to_rgb(text.get_color()))
        old=next((h for h in palette if np.allclose(rgb,to_rgb(h),atol=1e-7)),None)
        if old is None:continue
        box=text.get_window_extent(renderer)
        left,bottom=inv.transform([box.x0,box.y0]);right,top=inv.transform([box.x1,box.y1])
        midx=(left+right)/2;midy=(top+bottom)/2
        if text in patient_ticks:
            x,y,w,h=midx-1.15,bottom+.7,2.3,.65;placement='below patient tick'
        elif text.axes is dimension_axis and text in a.TEXT:
            x,y,w,h=right+.45,midy-.55,1.1,1.1;placement='right of direct curve label'
        elif float(text.get_rotation())%180!=0:
            x,y,w,h=left-.85,midy-.9,.5,1.8;placement='beside vertical label'
        else:
            x,y,w,h=left-1.65,midy-.55,1.1,1.1;placement='left of label'
        text.set_color(a.INK)
        patch=Rectangle((x,y),w,h,facecolor=old,edgecolor='none',zorder=30,clip_on=False,transform=a.base.transData)
        patch.set_gid('typography_key_'+str(len(keys)+1));a.fig.add_artist(patch)
        assert x>=0 and y>=0 and x+w<=a.WIDTH and y+h<=a.HEIGHT,(text.get_text(),x,y,w,h)
        keys.append({'text':text.get_text(),'prior_color':old,'text_color':a.INK,'placement':placement,'key_mm':[x,y,w,h],'text_bounds_mm':[left,top,right,bottom]})
    assert len(rho_changes)==2
    (out/'TYPOGRAPHY_CHANGES.json').write_text(json.dumps({'scope':'text colors plus keys and two Symbol rho glyphs only','symbol_source':str(source),'embedded_subset':str(target.relative_to(out)),'rho_changes':rho_changes,'black_labels_with_keys':keys,'new_color_key_count':len(keys)},ensure_ascii=False,indent=2),encoding='utf-8')

def embed_symbol_svg(path,out):
    tree=etree.parse(str(path));root=tree.getroot();ns='http://www.w3.org/2000/svg'
    definitions=root.find(f'{{{ns}}}defs')
    if definitions is None:definitions=etree.SubElement(root,f'{{{ns}}}defs')
    encoded=base64.b64encode((out/'assets/Symbol-rho-unicode.ttf').read_bytes()).decode('ascii')
    for existing in list(definitions.findall(f'{{{ns}}}style')):
        if '@font-face' in (existing.text or '') and 'Symbol' in (existing.text or ''):definitions.remove(existing)
    for t in root.findall(f'.//{{{ns}}}text'):
        if ''.join(t.itertext())=='ρ':t.set('style',re.sub(r'font-family:\s*[^;]+',"font-family: 'Symbol'",t.get('style','')))
    style=etree.SubElement(definitions,f'{{{ns}}}style',type='text/css',id='symbol_font_face')
    style.text="@font-face {font-family: 'Symbol'; src: url(data:font/ttf;base64,"+encoded+") format('truetype'); font-weight: normal; font-style: normal;}"
    tree.write(str(path),encoding='utf-8',xml_declaration=True)
