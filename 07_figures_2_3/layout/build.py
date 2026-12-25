from pathlib import Path
import re, runpy, json, hashlib
import pymupdf as pdf
from palette import *
import legends
from roi_grid import grid,verify_grid
from PIL import Image
root=Path(__file__).resolve().parent
out=root/'figures'; out.mkdir(exist_ok=True)
prev=root/'preview';prev.mkdir(exist_ok=True)
c=CLASS_COLORS
maps=[
{'647588':GOLD,'007876':BLUE,'D04A15':ROSE,'AB3E16':ROSE,
 'EDAA83':tint(ROSE,.66),'89A2B3':'#90959B','84A9B1':'#96A0AB','8199A1':'#818A95'},
{'254879':BLUE,'214582':BLUE,'007D78':BLUE,'CC571E':ROSE,'688499':'#737C86','67859C':'#737C86',
 'BFAEE7':c['assigned'],'27AAA6':c['cell_like'],'75A44F':c['noise'],'B86A8C':c['diffusion'],
 'CBD3DD':c['unscorable'],'775C3F':c['not_tested']}]
# D uses gold P99 ticks and E uses blue curves. The source shares a teal
# colour for these two roles. Use the vector shape and its panel position.
def recolor(i):
    d=pdf.open(root/'inputs'/f'Figure_{i}_EN.pdf')
    mp=maps[i-1]
    for x in range(1,d.xref_length()):
        if not d.xref_is_stream(x) or d.xref_get_key(x,'Subtype')[1]!='/Form': continue
        s=d.xref_stream(x)
        def repl(m):
            h=''.join('%02X'%round(float(k)*255) for k in m[1].split())
            if h not in mp: return m[0]
            target=mp[h]
            if i==1 and h=='647588' and m[2]==b'rg':target=GRAY
            if i==2 and h=='007D78':
                after=s[m.end():m.end()+260]
                pt=re.search(rb'(\d+[.0-9]*)\s+(\d+[.0-9]*)\s+(?:m|re)\b',after)
                if pt and float(pt[1])<374:target=GOLD
            return (' '.join('%.8f'%v for v in rgb(target))+' ').encode()+m[2]
        v=re.sub(rb'(?<![.0-9])([01](?:\.\d+)?\s+[01](?:\.\d+)?\s+[01](?:\.\d+)?)\s+(rg|RG)\b',repl,s)
        if s!=v:d.update_stream(x,v)
    if i==1:
        d.save(prev/"single_row.pdf",garbage=4,deflate=True)
        grid(d)
    d.save(out/f'Figure_{i}.pdf',garbage=4,deflate=True)
    a=d[0]
    a.get_pixmap(matrix=pdf.Matrix(2500/a.rect.width,2500/a.rect.width)).save(out/f'Figure_{i}.png')
    return d
def verify(i):
    s=pdf.open(root/'inputs'/('Figure_%d'%i+('_EN' if i<3 else '')+'.pdf'))[0]
    t=pdf.open(out/f'Figure_{i}.pdf')[0]
    if i==4:
        assert all(v in t.get_text() for v in ['GPX3','Calgary','Edinburgh','C17','E13','TLR2','−20.1%','+26.1%'])
        return
    if i==3:
        assert all(v in t.get_text() for v in ['GPX3','SOD2','Calgary','Hamburg','Fold enrichment','Extracellular exosome'])
        return
    if i==1:
        verify_grid(pdf.open(prev/"single_row.pdf")[0],t)
        a=Image.open(out/"Figure_1.png");a.thumbnail((960,1600));a.save(prev/"f1.png")
        return
    assert s.rect==t.rect and s.get_text()==t.get_text(),i
    assert [(x['type'],x['items']) for x in s.get_drawings()]==[(x['type'],x['items']) for x in t.get_drawings()],i
    if i<3:
        assert [x['digest'] for x in s.get_image_info(hashes=True)]==[x['digest'] for x in t.get_image_info(hashes=True)]
        r=pdf.Rect(0,0,s.rect.width,300 if i==1 else 485)
        assert s.get_pixmap(clip=r).samples==t.get_pixmap(clip=r).samples
    print('Text, size and vector geometry match:',i)
    a=Image.open(out/f'Figure_{i}.png');a.thumbnail((900,1100));a.save(prev/f'f{i}.png')
if __name__=='__main__':
    runpy.run_path(str(root/'chart_5.py'))
    runpy.run_path(str(root/'figure3.py'))
    runpy.run_path(str(root/'figure4.py'))
    figs=[recolor(i) for i in [1,2]]
    legends.make_reading_copy(figs)
    doc=pdf.open()
    for i in range(1,6):
        verify(i)
        with pdf.open(out/f'Figure_{i}.pdf') as q: doc.insert_pdf(q)
    doc.set_toc([[1,'Figure '+str(i),i] for i in range(1,6)])
    doc.save(out/'GPX3_Figures_1-5_Paul_Tol.pdf',garbage=4,deflate=True)
