from pathlib import Path
import json,hashlib,pymupdf as pdf,blurhash
from PIL import Image
P=Path(__file__).resolve().parent
S=pdf.open(P/'inputs/previous.pdf')
s=S[0]
assert abs(s.rect.width-1152)<.01
# Remove the retired axes' searchable labels before imposing the retained panels.
xref=next(i for i,n,par,rect in s.get_xobjects() if n=='fullpage' and par==1032)
stream=S.xref_stream(xref)
i=stream.index(b'q\n386 751.19998');j=stream.index(b'q\n450 646.19998',i)
S.update_stream(xref,stream[:i]+stream[j:])
doc=pdf.open();page=doc.new_page(width=1152,height=1246)
def place(box,x,y,scale):
 r=pdf.Rect(box)
 page.show_pdf_page(pdf.Rect(x,y,x+r.width*scale,y+r.height*scale),S,0,clip=r)
place((0,0,1152,487),0,0,1)
place((0,491,369,1419),3,491,.808)
page.draw_line((310,496),(310,1234),color=(.79,.84,.89),width=1)
# Use the original E glyph in place of F. Exclude both former labels from the composition.
sc=1.082
place((411,741,1152,1420),317+25*sc,490,sc)
place((386,775,411,1420),317,490+34*sc,sc)
place((388,498,410,522),318,497,1)
# Standardize D marker to the same physical size as E and A–C.
page.draw_rect(pdf.Rect(3,492,27,520),color=None,fill=(1,1,1))
place((5,498,30,522),6,497,1)
final=P/'figures/Figure_2.pdf';doc.save(final,garbage=4,deflate=True)
check=pdf.open(final);f=check[0];assert 'CDF' not in f.get_text() and 'Unexplained' in f.get_text()
for k in [1,2]:
 r=pdf.Rect(0,0,1152,486);mat=pdf.Matrix(k,k)
 assert s.get_pixmap(clip=r,matrix=mat).samples==f.get_pixmap(clip=r,matrix=mat).samples
f.get_pixmap().save(P/'preview/Figure_2.png')
png=P/'figures/Figure_2.png';f.get_pixmap(matrix=pdf.Matrix(2.5,2.5)).save(png)
im=Image.open(png).convert('RGB');w,h=im.size;im.thumbnail((60,60))
data=dict(w=w,h=h,sha=hashlib.sha256(png.read_bytes()).hexdigest(),blurhash=blurhash.encode([[im.getpixel((x,y)) for x in range(im.width)] for y in range(im.height)],4,3))
(P/'preview/check.json').write_text(json.dumps(data))
print(data)
