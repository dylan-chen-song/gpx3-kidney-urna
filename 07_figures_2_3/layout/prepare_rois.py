"""Extract the two matched image pairs from Calgary's label-free paper exports."""
from pathlib import Path
import pymupdf as pdf
import sys
from PIL import Image,ImageChops
base=Path(__file__).resolve().parent
p=pdf.open(base/'inputs/Figure_1_EN.pdf')[0]
for j,k in enumerate(['1A_066','4A_067']):
    img=Image.open(next(Path(sys.argv[1]).glob(k+'*/*.png'))).convert('RGB')
    for col in (0,1):
        x=p.get_images()[j*2+col][0]
        px=pdf.Pixmap(p.parent,x)
        w,h=px.width,px.height
        left=col*((img.width-w)//2)
        raw=Image.frombytes('RGB',(w,h),px.samples)
        new=img.crop((left,0,left+w,h))
        diff=ImageChops.difference(raw,new).getbbox()
        assert diff and diff[2]<w*.065 and diff[3]<h*.065
        print(k,col,'only the letter region differs',diff)
        new.save(base/'inputs/roi'/f'{k}_{"AB"[col]}.png')
