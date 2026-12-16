from copy import deepcopy
from hashlib import sha256
from pathlib import Path
from lxml import etree as E
import sys

p=Path(sys.argv[1]).resolve()
src=p.parent/'Paper2_v2.3_Original_Figures_20261127/Figure1_Refined_1c_Preview.svg'
assert sha256(src.read_bytes()).hexdigest()=='19bd54f384c1c25f62599a1f74ece2aac0024b21d0c3b1179f55a1a17966b245'
a=E.parse(src).getroot()
b=deepcopy(a)
replacements=[
    ('text_118','GSE254145 (5 pairs) → test Δs against frozen W','Discovery direction test: GSE254145 (5 pairs)'),
    ('text_119','Independent bulk: GSE339484 (10) · GLASS (115)','Compatibility with frozen W: GSE339484 (10), GLASS (115)')
]
def index(root,id_):
    entries=root.xpath('//*[@id=$i]/*[local-name()="text"]',i=id_)
    assert len(entries)==1
    return entries[0]
for id_,old,new in replacements:
    elem=index(b,id_)
    assert elem.text==old
    elem.text=new
(p/'Figure1.svg').write_bytes(E.tostring(b,encoding='UTF-8',xml_declaration=True,standalone=True))
markup='<!doctype html><meta charset="utf-8"><style>@page{size:180mm 170mm;margin:0}html,body{margin:0;padding:0}svg{display:block}</style>'
(p/'QA/Figure1_print.html').write_text(markup+E.tostring(b,encoding='unicode'),encoding='utf-8')
for id_,old,_ in replacements:index(b,id_).text=old
assert E.tostring(a,method='c14n')==E.tostring(b,method='c14n')
print('Two SVG text nodes updated; artwork and layout verified against baseline.')

