"""Optional: extract independent figure and legend assets from the archived editions."""
import json, re
from pathlib import Path
import pymupdf as pdf
root=Path(__file__).resolve().parent
(root/'assets').mkdir(exist_ok=True)
layout={}
for f in sorted((root/'original').glob('*.pdf')):
    doc=pdf.open(f)
    pages=[]
    for p in doc:
        entry={'size':list(p.rect)[2:], 'layers':[]}
        for x,name,parent,_ in p.get_xobjects():
            if parent: continue
            role='figure' if name=='fzFrm0' else 'legend'
            file=f'{f.stem}_p{p.number+1}_{role}.pdf'
            matrix=doc.xref_get_key(x,'Matrix')[1]
            box=doc.xref_get_key(x,'BBox')[1]
            entry['layers'].append(dict(file=file,matrix=matrix))
            # Use the original unscaled form, isolated from the other page layers.
            with pdf.open(f) as tmp:
                tmp.set_toc([])
                tmp.xref_set_key(p.xref,'MediaBox',box)
                inner=tmp.xref_get_key(x,'Resources/XObject/fullpage')[1]
                tmp.xref_set_key(p.xref,'Resources','<</XObject<</art '+inner+'>>>>')
                stream=tmp.get_new_xref()
                tmp.update_object(stream,'<<>>')
                tmp.update_stream(stream,b'q /art Do Q')
                tmp.xref_set_key(p.xref,'Contents',f'{stream} 0 R')
                tmp.select([p.number])
                if not (root/'assets'/file).exists():
                    tmp.save(root/'assets'/file,garbage=3,deflate=True)
        entry['divider']=p.read_contents().decode().split('Do Q',1)[1].split('q /fzFrm1')[0].strip()
        pages.append(entry)
    layout[f.name]=dict(pages=pages,bookmarks=doc.get_toc())
if not (root/'layout.json').exists():
    (root/'layout.json').write_text(json.dumps(layout,ensure_ascii=False,indent=2),encoding='utf8')
