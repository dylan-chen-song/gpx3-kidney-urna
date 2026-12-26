from gallery import *
dest=Path(sys.argv[2]);data=json.loads(Path('review/data.json').read_text())
for r in data:
 j=r['id'];r['thumb']=enc(Image.open(f'review/{j}_0.jpg').resize((180,180)))
 pics=[]
 for k in range(5):
  im=Image.open(f'review/{j}_{k}.jpg')
  if im.width>600:im=im.resize((600,600),Image.Resampling.LANCZOS)
  f=io.BytesIO();im.save(f,format='JPEG',quality=86,subsampling=0,optimize=True);pics.append('data:image/jpeg;base64,'+base64.b64encode(f.getvalue()).decode())
 r['data']=pics
(dest/'GPX3_Mesmer_34.html').write_text(Path('viewer.htm').read_text().replace('__DATA__',json.dumps(data,separators=(',',':'))).replace('__PTS__',Path('points.json').read_text()))
def sheet(ids,file,W):
 H=W+57;im=Image.new('RGB',(4*W+5*12,128+H*len(ids)),'#0d141f')
 text(im,16,29,'CALGARY     /     细胞分割对照',24,'#fff');text(im,im.width-541,29,'差异图中橙色仅 Mesmer 覆盖，蓝色仅原掩膜覆盖',18,'#deebf6')
 for k,(title,color) in enumerate(zip(['预染膜信号 + DAPI','原始细胞掩膜','Mesmer 整细胞','覆盖差异'],['#eef3f8','#6bd4fc','#ffb35c','#eef3f8'])):
  text(im,k*(W+12)+12,82,title,21,color)
 for row,j in enumerate(ids):
  y=110+row*H;r=next(i for i in data if i['id']==j)
  code='#'+str(int(j[1:])) if j.startswith('A') else j
  text(im,13,y+17,code+'     /     '+r['f'].replace('_','   F')+'     ·     '+r['sample']+'      ·      '+str(round(r['L']*.120280945,1))+' 微米方窗',18,'#c9d8e6')
  for k in range(4):im.paste(Image.open('review/'+j+'_'+str(k)+'.jpg').resize((W,W),Image.Resampling.LANCZOS),(12+k*(W+12),y+42))
 im.save(file,quality=94,subsampling=0)
sheet(['T12','T25','T20'],dest/'GPX3_Mesmer_examples.jpg',360)
sheet(['A11','A04'],dest/'GPX3_Mesmer_F010.jpg',360)
Path('sheets').mkdir(exist_ok=True)
for i in range(0,34,4):sheet([r['id'] for r in data[i:i+4]],'sheets/page%02d.jpg'%(1+i//4),490)
