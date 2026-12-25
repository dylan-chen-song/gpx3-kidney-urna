"""Reflow the archived vector layers without resampling microscopy or plotted points."""
import pymupdf as pdf
import re
from pathlib import Path
from PIL import Image,ImageChops
root=Path(__file__).resolve().parent
extra=638
def grid(d):
    p=d[0]; old_h=p.rect.height; h=old_h+extra
    a=next(x for x,name,par,_ in p.get_xobjects() if name=='art')
    stream=d.xref_stream(a)
    layers=list(re.finditer(rb'\nq\n[0-9.]+ 0 0 [0-9.]+ [0-9.]+ [0-9.]+ cm\n/fzImg[0-3] Do',stream))
    assert len(layers)==4
    end=stream.index(b'\nq\nBT',layers[-1].end())
    cuts=[m.start() for m in layers]+[end]
    suffix=stream[end:]
    suffix,n=re.subn(rb'\nq\nBT\n1 0 0 1 [0-9.]+ 87[46][.0-9]* Tm\n/hebo (21|13) Tf [^\n]+\nET\nQ',b'',suffix)
    assert n==8
    old=p.get_image_info(xrefs=True)
    parts=[]; width=425; scale=width/223
    for i in range(4):
        info=old[i]; x0,y0,x1,y1=info['bbox']
        row,col=divmod(i,2)
        field=['1A_066','4A_067'][row]
        path=root/'inputs/roi'/f'{field}_{"AB"[col]}.png'
        image=Image.open(path).convert('RGB')
        assert image.size==(info['width'],info['height'])
        xref=info['xref']
        orig=pdf.Pixmap(d,xref)
        diff=ImageChops.difference(Image.frombytes('RGB',image.size,orig.samples),image).getbbox()
        assert diff and diff[2]<image.width*.065 and diff[3]<image.height*.065
        d.update_stream(xref,image.tobytes())
        x=65+col*435; top=42+row*437
        tx=x-x0*scale;ty=h-top-(old_h-y0)*scale
        parts.append(f'q {scale:.10f} 0 0 {scale:.10f} {tx:.10f} {ty:.10f} cm\n'.encode()+stream[cuts[i]:cuts[i+1]]+b'\nQ\n')
    d.update_stream(a,b''.join(parts)+suffix)
    d.xref_set_key(a,'BBox',f'[0 0 936 {h}]')
    p.set_mediabox(pdf.Rect(0,0,936,h))
    p=d.reload_page(p)
    def label(x,y,t,sz,bold=True):
        font=pdf.Font('hebo' if bold else 'helv')
        tag='GridBold' if bold else 'GridReg'
        p.insert_font(fontname=tag,fontbuffer=font.buffer)
        p.insert_text((x,y),t,fontname=tag,fontsize=sz,color=(.086,.18,.251))
    for x,k,title in [(65,'A','Optical image and cell outlines'),(500,'B','Other mRNA density')]:
        label(x,29,k,22);label(x+31,28,title,17)
    for row in range(2):label(9,[260,690][row],'ROI '+str(row+1),16)
    assert all(k in p.get_text() for k in ['ROI 1','ROI 2'])
    return d
def verify_grid(old,new):
    assert abs(new.rect.height-old.rect.height-extra)<.001
    assert len(old.get_drawings())==len(new.get_drawings())
    assert len(new.get_image_info())==5
    assert len([e for e in new.get_image_info() if abs(e['bbox'][2]-e['bbox'][0]-425)<.01])==4
    # Match the original PDF origin before rasterizing to avoid subpixel rounding after translation.
    new.set_mediabox(old.rect)
    for z in [1,2]:
        a=old.get_pixmap(matrix=pdf.Matrix(z,z),clip=(0,267,936,old.rect.height))
        b=new.get_pixmap(matrix=pdf.Matrix(z,z),clip=(0,267,936,new.rect.height))
        assert a.samples==b.samples
    print('Original scale key and panels C-E: identical pixels at 72 and 144 dpi')
