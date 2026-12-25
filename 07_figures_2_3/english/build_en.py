"""Rebuild the English main figures from the archived vector plates and the single-field export."""
from pathlib import Path
import json, re, csv
import pymupdf as pdf
root=Path(__file__).resolve().parent
src=root/'source'; out=root/'figures'; out.mkdir(exist_ok=True)
ink=(.078,.184,.254); teal=(0,.415,.424); grey=(.22,.34,.43)
line=(.78,.84,.88)
def label(p,box,t,fs=12,b=False,align='center',col=ink,rot=0):
    if not t: return
    x,y,X,Y=box
    fn='hebo' if b else 'helv'
    w=(Y-y if rot else X-x)
    fs=min(fs,(w-1)/pdf.get_text_length(t,fontname=fn,fontsize=1))
    tw=pdf.get_text_length(t,fontname=fn,fontsize=fs)
    if rot: pos=((X+x)/2+.35*fs,(Y+y+tw)/2)
    else: pos=({'center':(x+X-tw)/2,'left':x,'right':X-tw}[align],(y+Y)/2+.34*fs)
    tag=('ENBold' if b else 'ENReg')+str(round(p.rect.height))
    p.insert_font(fontname=tag,fontbuffer=pdf.Font(fn).buffer)
    p.insert_text(pos,t,fontname=tag,fontsize=fs,color=col,rotate=rot)
def replace(p,box,t,fs=12,b=False,align='center',col=ink,rot=0):
    p.draw_rect(box,color=None,fill=(1,1,1))
    label(p,box,t,fs,b,align,col,rot)
def source(num):
    d=pdf.open(src/f'GPX3_Figures_1-2_v2_CN_p{num}_figure.pdf')
    p=d[0]; a=next(x for x,name,par,_ in p.get_xobjects() if name=='art')
    if num==3:
        # Keep only the D-F vector form. Do not embed the old A-C rows, even off the page.
        v=next(x for x,name,par,_ in p.get_xobjects() if name=='fzFrm0' and par==a)
        d.xref_set_key(a,'Resources','<</XObject<</fzFrm0 %d 0 R>>>>'%v)
        d.update_stream(a,b'q /fzFrm0 Do Q')
    else:
        s=d.xref_stream(a)
        # Remove Chinese legend strings (preserve the data, markers and bitmap color scale).
        s=re.sub(rb'BT(?:(?!ET).)*?ET',lambda m:b'' if b'/china-s' in m[0] or (b'/helv ' in m[0] and b'<30>' not in m[0] and b'<36352b>' not in m[0]) else m[0],s,flags=re.S)
        d.update_stream(a,s)
    return d
def fig1():
    d=source(1);p=d[0]
    for box,t in [((73,269,248,298),'Assigned GPX3'),((272,269,458,298),'Unassigned GPX3'),((460,269,626,298),'Other mRNA density'),((790,269,933,298),'65+    spots / 9 µm²')]:
        replace(p,box,t,13,False,'left')
    replace(p,(625,270,647,297),'0',12)
    for box,t in [((146,318,257,345),'Other genes (global)'),((279,318,344,345),'Expected'),((364,318,473,345),'Observed GPX3')]:
        replace(p,box,t,11.3,False,'left')
    for j,t in enumerate(['1A','2A','3A','4A','Bx 1-3','Bx 4-6','Bx 7-9','Nephr.','MTB1']):
        y=384.5+21.72*j
        replace(p,(119,y-8,169,y+8),t,11.2,False,'right')
    for j in range(9):
        y=663.8+21.72*j
        replace(p,(118,y-8,169,y+8),'H'+str(j+1),11.2,False,'right')
    for y,s in zip([674.5,717.7,761.3,804.7,837.3],'ABCDE'):
        replace(p,(9,y-9,106,y+9),'Run '+s,11.3,True,'left')
    replace(p,(171,588,455,611),'CosMx    Unassigned GPX3 (%)',12)
    replace(p,(171,866,455,892),'Hamburg   /   Xenium    Unassigned GPX3 (%)',12)
    replace(p,(546,477,575,725),'Xenium    Mean observed - expected (pp)',12,rot=90)
    replace(p,(613,847,918,870),'CosMx    Mean observed - expected (pp)',12)
    return d
def bottom():
    d=source(3);p=d[0]
    replace(p,(71,12,162,39),'Negative probes',11.5,False,'left')
    replace(p,(177,12,266,39),'Probe P99',12,False,'left')
    replace(p,(137,904,343,929),'Unassigned detections',13)
    replace(p,(386,62,416,181),'Observed CDF',12.5,rot=90)
    replace(p,(613,210,967,239),'Fitted Rayleigh CDF',13)
    for x,r,t in [(450,525,'Assigned'),(545,622,'Cell-like'),(641,715,'Noise'),(735,836,'Diffusion-compatible'),(854,935,'Unexplained'),(952,1051,'Unscorable'),(1070,1151,'Not tested')]:
        replace(p,(x,257,r,286),t,11.7,False,'left')
    replace(p,(433,298,637,322),'Unassigned detections (%)',12.6,True)
    replace(p,(678,298,1142,322),'All detections (%)',12.6,True)
    for x in [485,799]:
        replace(p,(x-45,330,x+45,348),'All genes',11.8,True)
    replace(p,(434,350,637,371),'Center: unexplained fraction',10.9,False,'center',(.13,.27,.51))
    for x in [902,1118]:
        replace(p,(x-35,349,x+29,371),'',10,False,'center',grey)
        label(p,(x-40,349,x-21,371),'100',10,False,'center',grey)
        label(p,(x-17,349,x+24,371),'uRNA',10,False,'center',grey)
    return d
def fig2():
    sample=json.loads(next(src.glob('06_*.json')).read_text())
    assert sample['field']=='2A_036' and sample['scale_um']==25
    d=pdf.open(); w=1152; start=488
    base=bottom();p=d.new_page(width=w,height=start+base[0].rect.height)
    p.show_pdf_page((pdf.Rect(0,start,w,p.rect.height)),base,0)
    for j,(k,t) in enumerate([('A','Optical image and cell masks'),('B','Local mRNA density'),('C','Maximum cosine similarity')]):
        x=10+j*379
        label(p,(x,3,x+23,36),k,22,True,'left')
        label(p,(x+29,5,x+371,36),t,17,True,'left')
    h=1132*1611/4542
    p.insert_image(pdf.Rect(10,41,1142,41+h),filename=str(src/sample['figure']))
    label(p,(12,448,650,475),'Calgary    /    2A_036    /    332 GPX3 detections',14,False,'left',grey)
    label(p,(694,448,1140,475),'Scale bars, 25 µm',14,False,'right',grey)
    p.draw_line((10,482),(1142,482),color=line,width=1.2)
    return d
def main():
    figs=[fig1(),fig2()]
    for i,d in enumerate(figs,1):
        d.save(out/f'Figure_{i}_EN.pdf',garbage=4,deflate=True)
        p=d[0];p.get_pixmap(matrix=pdf.Matrix(2500/p.rect.width,2500/p.rect.width)).save(out/f'Figure_{i}_EN.png')
        p.get_pixmap().save(root/f'check{i}.png')
    make_reading_copy(figs)
if __name__=='__main__':
    from legends import make_reading_copy
    main()
