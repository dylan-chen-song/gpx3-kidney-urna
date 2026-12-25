'use strict'
const dim=171, lengthGrid=dim*dim, codes=['已指派','细胞样','Other','不可评分'], letters='ABCD'
const titles=['光学结构','mRNA 密度','最大余弦相似度','阈值分类区域']
const spectrum=['#24143e','#482f79','#3866aa','#199da6','#79cf8b','#f2e65c']
const region=['#252c39','#157f81','#ac592f','#303646']
const densColors=['#09101f','#101d35','#18304c','#214c65','#2d7481','#53a19d','#a4cda5','#fceca8']
const rules={tx:'转录本加权 Q10',grid:'网格等权 Q10',custom:'手动阈值'}
let rule='tx',paperMode=true,cutoff=0,sim,den,flags,runs,cosLayer,classLayer,railSig='',lastProbe=null
const shortName=v=>codes[v||0],simText=v=>v==null||!Number.isFinite(v)?'不可评分':v.toFixed(5)
const currentCode=(p,l)=>p[2]?null:p[3]===3?3:l.rule==='tx'||p[6]==null?p[3]:p[6]>l.threshold?1:2
const formalStats=ps=>getStats(ps,{...layers(),rule:'tx'})
const cellIndex=(x,y)=>Math.floor(y*PX/3)*dim+Math.floor(x*PX/3)
const rgb=s=>[1,3,5].map(i=>parseInt(s.slice(i,i+2),16))
const heatLut=Array.from({length:1001},(_,i)=>{let q=i/1000*(spectrum.length-1),j=Math.min(spectrum.length-2,Math.floor(q)),a=rgb(spectrum[j]),b=rgb(spectrum[j+1]);return a.map((v,k)=>Math.round(v+(b[k]-v)*(q-j)))})
const regionLut=region.map(rgb)
async function binary(path){let r=await fetch(path);if(!r.ok)throw Error('缺失数据 '+path);return r.arrayBuffer()}
function mapLayer(heat){
 let cv=document.createElement('canvas');cv.width=cv.height=dim
 let ctx=cv.getContext('2d'),data=ctx.createImageData(dim,dim)
 for(let i=0;i<lengthGrid;i++){
  let color=flags[i]?regionLut[3]:heat?heatLut[clamp(Math.round(sim[i]*1000),0,1000)]:regionLut[sim[i]>cutoff?1:2]
  data.data.set(color,i*4);data.data[i*4+3]=255
 }
 ctx.putImageData(data,0,0);return cv
}
function setupGrid(buf,mask){
 if(buf.byteLength!==9*lengthGrid)throw Error('余弦网格尺寸错误')
 sim=new Float32Array(buf,0,lengthGrid);den=new Float32Array(buf,4*lengthGrid,lengthGrid);flags=new Uint8Array(buf,8*lengthGrid,lengthGrid);runs=new Uint32Array(mask)
 if(runs[runs.length-2]!==N*N)throw Error('掩膜尺寸错误')
 for(let p of pts){
  let i=cellIndex(p[0],p[1]);p[6]=flags[i]?null:sim[i];p[7]=flags[i]
  if(!p[2]&&(flags[i]?3:sim[i]>field.threshold?1:2)!==p[3])throw Error('逐点分类与冻结值不符')
 }
 lastProbe=null;$('readout').textContent='在任一图悬停查看局部信息'
 if(rule!=='custom')cutoff=rule==='tx'?field.threshold:field.gridThreshold
 cosLayer=mapLayer(true);classLayer=mapLayer(false)
}
function labelAt(x,y){
 let a=0,b=runs.length/2,t=y*N+x
 while(a<b){let m=(a+b)>>1;if(runs[m*2]<=t)a=m+1;else b=m}
 return runs[2*a+1]
}
function localDensity(x,y){
 let fx=clamp((x+.5)*PX/3-.5,0,170),fy=clamp((y+.5)*PX/3-.5,0,170),a=Math.floor(fx),b=Math.floor(fy),u=fx-a,v=fy-b,i=b*dim+a
 return (1-v)*((1-u)*den[i]+u*den[i+1])+v*((1-u)*den[i+dim]+u*den[i+dim+1])
}
function inspect(p){
 if(!ready||!p)return
 lastProbe=p;let x=Math.round(p[0]),y=Math.round(p[1]),i=cellIndex(x,y),id=labelAt(x,y)
 let best=(val('radius')+4)*N/view.z/size,near=null
 for(let q of pts){let dx=q[0]-p[0],dy=q[1]-p[1];if(Math.abs(dx)>best||Math.abs(dy)>best)continue;let d=Math.hypot(dx,dy);if(d<best){near=q;best=d}}
 let line=(n,v)=>'<span>'+n+' <b>'+v+'</b></span>'
 $('readout').innerHTML=line('余弦',simText(flags[i]?null:sim[i]))+line('阈值',cutoff.toFixed(5))+line('密度',localDensity(x,y).toFixed(2)+' / 9 μm²')+line('掩膜',id?'内 #'+id:'外')+line('区域',shortName(flags[i]?3:sim[i]>cutoff?1:2))+line('邻近点 · 正式 → 当前',near?shortName(near[3])+' → '+shortName(currentCode(near,layers())):'—')
}
function updateBadge(){
 if(!field)return
 $('original').textContent='原始阈值 '+field.threshold.toFixed(6)
 $('thresholdNow').textContent=cutoff.toFixed(6)
 $('thresholdNow').title=String(cutoff)
 $('cut').value=cutoff
 for(let k of ['tx','grid']){$(k).classList.toggle('on',rule===k);$(k).querySelector('small').textContent=(k==='tx'?field.threshold:field.gridThreshold).toFixed(6)}
 $('paper').textContent=paperMode?'✓ 论文模式':'恢复论文模式'
 $('paper').classList.toggle('locked',paperMode)
 $('exportStatus').textContent=paperMode?'论文模式':'探索参数'
 $('exportStatus').className=paperMode?'approved':'warn'
 $('thresholdPanel').classList.toggle('explore',!paperMode)
 $('thresholdPanel').dataset.mode=paperMode?'论文':'探索'
 $('baseline').title=rules[rule]
 $('modeText').textContent=paperMode?'正式参数':'探索参数'
 $('modeText').className=paperMode?'approved':'warn'
}
function checkPaper(){
 if(!val('r2')||val('radius')!==2.6||val('alpha')!==42||val('opacity')!==95)paperMode=false
}
function setRule(k,value){
 if(!ready||busy)return
 rule=k;cutoff=k==='tx'?field.threshold:k==='grid'?field.gridThreshold:Number(value)
 paperMode=false;classLayer=mapLayer(false);$('popover').hidden=true;renderStats();inspect(lastProbe);draw()
}
function paper(){
 if(!ready||busy)return
 for(let [k,v] of Object.entries({radius:2.6,opacity:95,alpha:42,filter:'all'}))$(k).value=v
 for(let k of ['r2','points','c0','c1','c2','c3','c4','mask','lines'])$(k).checked=true
 $('paint').value='r2';$('outmask').checked=$('outlines').checked=true;$('outroi').checked=false
 setRule('tx');paperMode=true;updateBadge();toast('已恢复主分析阈值、点样式和固定色标')
}
function renderRail(){
 if(!field)return;let sig=results.map(f=>f.key).join('|')+val('order')+db.stars.join(',')
 if(railSig!==sig){
  railSig=sig
  $('film').innerHTML=results.map(f=>'<button data-key="'+f.key+'"><img loading="lazy" src="data/'+f.key+'/thumb.jpg" alt=""><span><b>'+f.key+(db.stars.includes(f.key)?' ★':'')+'</b><small>'+esc(f.sample)+'</small><em>'+metricLabel(f)+'</em></span></button>').join('')||'<p class="small">没有匹配的视野</p>'
 }
 syncRail()
}
function metricLabel(f){let k=val('order');return k==='cell'?'细胞样 '+f.cell:k==='total'?'全部 '+f.total:k==='ratio'?'未指派 '+pct(f.other,f.outside):k==='frac'?'占全部 '+pct(f.other,f.total):'Other '+fmt(f.other)}
function syncRail(){
 if(!$('film')||!field)return
 let sel=$('film').querySelector('.active'),next=$('film').querySelector('[data-key="'+field.key+'"]')
 if(sel!==next){sel?.classList.remove('active');next?.classList.add('active');next?.scrollIntoView({block:'nearest'})}
}
let galleryObserver=null
function gallery(which='all'){
 modal('视野画廊','<div class="gtools"><div class="seg"><button data-page="all">全部视野</button><button data-page="saved">收藏视野</button><button data-page="regions">收藏选区</button><button data-page="notes">全部选区</button></div><input type="search" placeholder="搜索视野、标签或备注" id="gfilter"><select id="gsort"><option value="key">视野编号</option><option value="other">Other 点数</option><option value="ratio">Other 占未指派</option><option value="frac">Other 占全部</option><option value="cell">Cell-like 点数</option><option value="total">全部 GPX3</option></select><button id="gdir">↓</button></div><div class="row gline"><span id="gcount"></span><span>原始光学缩略图 · 计数均按正式标签</span></div><div id="cards"></div>')
 $('dialog').classList.add('wideModal');let desc=descending
 $('gsort').value=val('order')
 function populate(){
  galleryObserver?.disconnect()
  document.querySelectorAll('[data-page]').forEach(b=>b.classList.toggle('on',b.dataset.page===which))
  $('gdir').textContent=desc?'↓':'↑'
  let q=val('gfilter').trim().toLowerCase(),k=val('gsort'),areas=['regions','notes'].includes(which)
  let rows=areas?db.notes.filter(n=>which==='notes'||n.favorite).map(n=>({f:fields.find(f=>f.key===n.key),n,s:n.formalStats||n.stats})):fields.filter(f=>which==='all'||db.stars.includes(f.key)).map(f=>({f,s:f}))
  rows=rows.filter(({f,n})=>[f.key,f.sample,n?.category||'',n?.memo||''].join(' ').toLowerCase().includes(q))
  const score=({s})=>k==='ratio'?s.other/s.outside:k==='frac'?s.other/s.total:s[k]
  rows.sort((a,b)=>{
    let tie=a.f.key.localeCompare(b.f.key);if(k==='key')return tie*(desc?-1:1)
    let x=score(a),y=score(b);if(!Number.isFinite(x)||!Number.isFinite(y))return Number.isFinite(x)?-1:Number.isFinite(y)?1:tie
    return (desc?y-x:x-y)||tie
  })
  $('gcount').textContent=rows.length+(areas?' 个选区':' 个视野')
  $('cards').innerHTML=rows.map(({f,n,s},i)=>{
   let mark=n?n.favorite:db.stars.includes(f.key)
   return '<div class="card" data-i="'+i+'"><button class="cover"><canvas width="360" height="360"></canvas><b>'+f.key+'</b></button><button class="bookmark '+(mark?'saved':'')+'" title="切换收藏">'+(mark?'★':'☆')+'</button><div class="cardBody"><strong>'+esc(n?n.category:f.sample)+'</strong>'+(n?'<p>'+esc(n.memo||f.sample)+'</p>':'')+'<div><span>Other <b>'+fmt(s.other)+'</b></span><span>细胞样 <b>'+fmt(s.cell)+'</b></span></div><div><span>占未指派 '+pct(s.other,s.outside)+'</span><span>占全部 '+pct(s.other,s.total)+'</span></div></div></div>'
  }).join('')||'<p class="empty">没有符合条件的候选。可在视野或选区旁点 ☆ 收藏。</p>'
  $('cards').scrollTop=0
  galleryObserver=new IntersectionObserver(entries=>{for(let e of entries){if(!e.isIntersecting)continue;let el=e.target;galleryObserver.unobserve(el);let {f,n}=rows[+el.dataset.i];let im=new Image();im.src='data/'+f.key+'/thumb.jpg';im.onload=()=>{
   let c=el.querySelector('canvas').getContext('2d'),x=0,y=0,w=N
   if(n){let [u,v,a,b]=bounds(n.v);w=Math.min(N,Math.max(a,b)*1.18);x=clamp(u+a/2-w/2,0,N-w);y=clamp(v+b/2-w/2,0,N-w)}
   c.drawImage(im,x/N*480,y/N*480,w/N*480,w/N*480,0,0,360,360)
   if(n){c.beginPath();n.v.forEach(([a,b],j)=>c[j?'lineTo':'moveTo']((a-x)*360/w,(b-y)*360/w));c.closePath();c.strokeStyle='#ffe687';c.lineWidth=2;c.stroke()}
  }}},{root:$('cards'),rootMargin:'320px'})
  for(let el of $('cards').querySelectorAll('.card'))galleryObserver.observe(el)
  $('cards').onclick=async e=>{
   let el=e.target.closest('.card');if(!el)return;let {f,n}=rows[+el.dataset.i]
   if(e.target.closest('.bookmark')){
    if(n)n.favorite=!n.favorite;else db.stars=db.stars.includes(f.key)?db.stars.filter(x=>x!==f.key):[...db.stars,f.key]
    let saved=n?n.favorite:db.stars.includes(f.key);let bm=el.querySelector('.bookmark');bm.textContent=saved?'★':'☆';bm.classList.toggle('saved',saved)
    if(!saved&&['saved','regions'].includes(which)){el.remove();$('gcount').textContent=$('cards').children.length+(areas?' 个选区':' 个视野')}
    renderNotes();filterList();save();return
   }
   $('dialog').close();$('slide').value='';$('sample').value='';$('query').value='';starOnly=which==='saved'
   $('sample').length=1;for(let name of new Set(fields.map(f=>f.sample)))$('sample').add(new Option(name,name))
   $('order').value=k;descending=desc;await go(f.key)
   if(n){sel=n.id;$('roi').checked=true;document.querySelector('aside').hidden=false;tab(true);renderNotes();locate()}else tab(false)
  }
 }
 for(let b of $('content').querySelectorAll('[data-page]'))b.onclick=()=>{which=b.dataset.page;populate()}
 $('gsort').onchange=()=>{desc=val('gsort')!=='key';populate()};$('gdir').onclick=()=>{desc=!desc;populate()};$('gfilter').oninput=populate
 populate()
}
function prepareMenu(){
 $('exploreRow').hidden=paperMode;$('exploreCheck').checked=false;$('exploreCheck').dataset.signature=String(cutoff);$('outmask').checked=val('mask');$('outlines').checked=val('lines')
 $('paint').value=val('points')?val('r2')?'r2':'base':'none'
 $('crop').querySelector('[value="selection"]').disabled=!active()
 if(!active()&&val('crop')==='selection')$('crop').value='view'
 updateBadge()
}
function footer(c,side,W,H,F,l){
 let u=W/660;c.save();c.translate(0,H);c.scale(u,F/44);c.fillStyle='white';c.fillRect(0,0,660,44);c.fillStyle='#182a39';c.font='600 14px Arial';c.textBaseline='middle'
 function tag(x,t,col){c.fillStyle=col;c.fillRect(x,15,14,14);c.fillStyle='#182a39';c.fillText(t,x+21,23)}
 function gradient(x,w,col,idx){let g=c.createLinearGradient(x,0,x+w,0);col.forEach((v,i)=>g.addColorStop(idx?idx[i]/65:i/(col.length-1),v));c.fillStyle=g;c.fillRect(x,16,w,12);c.fillStyle='#182a39'}
 if(side===0){
  if(!l.points||!l.dotsA){c.fillText({optical:'CellComposite',membrane:'CD298/B2M',dapi:'DAPI'}[l.channel]+(l.mask?'   +   CellLabels':''),24,22)}
  else{let codes=l.r2?[0,1,2,3]:[0,4];let shown=codes.filter(i=>l['c'+i]&&(i?l.filter!=='in':l.filter!=='out'))
   shown.forEach((i,j)=>{let x=22+j*630/shown.length;dot(c,x,22,6,i);c.fillStyle='#182a39';c.fillText(['Assigned','Cell-like','Other','Unscored','Unassigned'][i],x+14,23)})
  }
 }else if(side===1){c.fillText('mRNA / 9 μm²',24,22);c.fillText('0',194,22);gradient(215,377,densColors,[0,2,5,10,20,35,50,65]);c.fillText('65+',603,22)}
 else if(side===2){c.fillText('Cosine similarity',24,22);c.fillText('0',173,22);gradient(195,280,spectrum);c.fillText('1',484,22);tag(532,'Unscored',region[3])}
 else{tag(24,'Cell-like',region[1]);tag(171,'Other',region[2]);tag(309,'Unscored',region[3]);c.fillText('T = '+l.threshold.toFixed(6),493,22)}
 c.restore()
}
async function exportFigure(){
 if(!ready||busy||!images[val('channel')])return
 const panels=Array.from(letters).filter(k=>val('out'+k)),formats=['png','tiff','pdf'].filter(val)
 if(!panels.length||!formats.length)return toast('请选择面板和文件格式',true)
 let n=active(),crop=val('crop')
 if(crop==='selection'&&!n)return toast('请先选择一个选区',true)
 let [x,y,w,h]=crop==='selection'?bounds(n.v):crop==='view'?viewport():[0,0,N,N]
 let right=Math.min(N,Math.floor(x+w)+1),bottom=Math.min(N,Math.floor(y+h)+1)
 x=Math.ceil(x);y=Math.ceil(y);let W=right-x,H=bottom-y,box=[x,y,W,H]
 if(W<1||H<1)return toast('请重新选择范围',true)
 let F=Math.max(1,Math.round(W/15)),gap=Math.max(1,Math.round(W*.008)),paint=val('paint')
 let l={...layers(),W,H,points:paint!=='none',r2:paint==='r2',lines:val('outlines'),mask:val('outmask'),roi:val('outroi')}
 let isPaper=paperMode&&rule==='tx'&&cutoff===field.threshold
 if(!isPaper&&(!$('exploreCheck').checked||$('exploreCheck').dataset.signature!==String(cutoff))){
  $('exploreCheck').dataset.signature=String(cutoff);$('exploreCheck').checked=false;$('exploreRow').hidden=false;return toast('探索参数导出须确认，或点击论文模式恢复',true)
 }
 let rows=pts.filter(p=>p[0]>=x&&p[1]>=y&&p[0]<right&&p[1]<bottom)
 if(crop!=='selection'||!paperMode||rule!=='tx'||rows.length!==n.stats.total)throw Error('wrong selection');let token=crypto.randomUUID().replaceAll('-',''),name=field.key+'_'+panels.join('')+'_'+(isPaper?'paper':'explore')+'_'+stamp()
 let meta={field:field.key,sample:field.sample,pkg:field.pkg,fov:field.fov,study:'Calgary · GSE325587',panels,layout:panels.length===4?'2 × 2':'1 × '+panels.length,mode:isPaper?'论文':'探索',crop,box_xywh:box,origin:'左上角，像素从 0 起，右下不含',pixel_um:PX,scale_um:scaleBar(W),panel_px:[W,H],legend_height_px:F,gap_px:gap,dpi:600,channel:channelNames[l.channel],alignment_px:l.channel==='optical'?[0,0]:field.shift,source_grid_um:3,sigma_um:2,background:.4,seed:12,fold:3,threshold:cutoff,rule:rules[rule],formal_Q10:field.threshold,grid_Q10:field.gridThreshold,unscored:'原始 flag 非零，调阈值时保持',layers:l,regionColors:region.slice(1),cosine:{limits:[0,1],colors:spectrum},density:{limits:[0,65],colors:densColors,levels:[2,5,10,20,35,50]},pointSymbols:names.map((s,i)=>[s,colors[i],sym[i]]),counts_formal:formalStats(rows),counts_current:getStats(rows,l),visible_by_panel:Object.fromEntries(panels.map(k=>[k,l['dots'+k]?getStats(rows,l).visible:0])),selection:n?{id:n.id,v:n.v,category:n.category,memo:n.memo}:null,regions:l.roi?notes().map(r=>({id:r.id,v:r.v})):[],created:new Date().toISOString()}
 let text=[(isPaper?'正式参数':'探索参数，请勿当作论文主分析')+' · '+field.key+' · '+field.sample,'Calgary 人肾 CosMx，GSE325587。原图左上坐标 ('+x+', '+y+')，图像区域 '+W+' × '+H+' px，比例尺 '+meta.scale_um+' μm。']
 for(let k of panels)text.push(k+'　'+[meta.channel+(l.mask?'，原始 CellLabels 轮廓。':'。'),'其余生物靶标 mRNA 密度，排除 GPX3 与对照，0–65 点 / 9 μm²。'+(l.lines?'等高线为 2、5、10、20、35、50。':''),'最大余弦相似度，固定色标 0–1，不可评分为灰色。','细胞样（青绿，分数 > 阈值）、Other（棕橙，分数 ≤ 阈值）、不可评分（灰）。'][letters.indexOf(k)]+' 显示 GPX3 '+meta.visible_by_panel[k]+' 点。')
 text.push('当前采用'+meta.rule+'，阈值 '+cutoff.toFixed(8)+'。原转录本加权 Q10 为 '+field.threshold.toFixed(8)+'，网格等权 Q10 为 '+field.gridThreshold.toFixed(8)+'。','固定参考，seed 12，十折留出，3 μm 网格，σ 2 μm，背景参数 0.4。不可评分区域单独保留。',l.points?(l.r2?'已指派为紫色空心圆，细胞样为青色菱形，Other 为橙色圆点，不可评分为粉色叉号。':'基础版以橙色表示未指派，紫色圆环表示已指派。'):'不显示 GPX3 点。','手选示例，仅用于展示。')
 busy=true;$('menu').hidden=true;$('wait').showModal()
 try{
  for(let i=0;i<panels.length;i++){
   $('progress').textContent='正在绘制面板 '+panels[i]+'  ·  '+(i+1)+' / '+panels.length
   let side=letters.indexOf(panels[i]),cv=document.createElement('canvas');cv.width=W;cv.height=H+F
   let c=cv.getContext('2d');c.save();c.beginPath();c.rect(0,0,W,H);c.clip();render(c,side,box,l,true);c.restore();footer(c,side,W,H,F,l)
   let b=await new Promise((ok,no)=>cv.toBlob(v=>v?ok(v):no(Error('面板编码失败')),'image/png'))
   await post('tile/'+token+'/'+i,b);cv.width=cv.height=1
  }
  $('progress').textContent='正在合成 '+formats.join('、').toUpperCase()+' …'
  let r=await post('compose',JSON.stringify({token,name,formats,number:panels.length,gap,meta,caption:text.join('\n')}))
  toast('已保存 '+r.size.join(' × ')+' px · '+formats.join(' / ').toUpperCase()+' 及图注');return r
 }finally{busy=false;$('wait').close();$('exploreCheck').checked=false}
}
function installFinal(){
 $('baseline').insertAdjacentHTML('afterend','<span id="modeText"></span>')
 $('figure').insertAdjacentHTML('beforebegin','<label id="exploreRow" hidden><input type="checkbox" id="exploreCheck">确认按探索参数导出</label>')
 document.body.insertAdjacentHTML('beforeend','<dialog id="wait"><h3 id="progress">正在准备导出…</h3></dialog>')
 $('wait').oncancel=e=>e.preventDefault()
 $('layout').onchange=resize
 $('rail').addEventListener('click',e=>{let el=e.target.closest('button[data-key]');if(el)go(el.dataset.key)})
 $('cut').oninput=e=>setRule('custom',e.target.value)
 click('grid',()=>setRule('grid'));click('tx',()=>setRule('tx'))
 click('reset',paper);click('paper',paper)
 click('gallery',()=>gallery('all'));click('candidates',()=>gallery('regions'))
 click('allnotes',()=>gallery('notes'))
 click('pin',()=>{let n=active();if(!n)return;backup();n.favorite=!n.favorite;renderNotes();save();toast(n.favorite?'已加入收藏选区':'已取消选区收藏')})
 click('figure',exportFigure)
 $('dialog').addEventListener('close',()=>galleryObserver?.disconnect())
 click('help',()=>modal('四图选图指南','<h3>查看与筛选</h3><p>上方按正式计数排序。画廊可切换全部视野、收藏视野、收藏选区和全部选区。点击缩略图定位，点星号收藏。画廊有独立的检索条件。每个图标题栏都可独立开关 GPX3，全局开关和类别过滤同时生效。滚轮缩放，拖动平移，悬停读取原图位置，单击查看重合记录。</p><h3>探索和论文模式</h3><p>C 为原生 3 μm 格上的连续最大余弦值，D 按当前阈值分区。灰色不可评分格不随阈值改变。阈值切换和拖动只改探索显示，正式标签不变。切换样本时两种 Q10 跟随样本，手动阈值保持固定。论文模式恢复原始加权 Q10、固定色标和点样式。整幅和选区统计会随阈值更新，样本摘要始终使用冻结结果。“当前可见”按类别开关计算，每图的 GPX3 总开关单独控制显示。</p><h3>选区与制图</h3><p>选择矩形拖框，或点击多边形顶点后回车。可编辑标签和备注，点击“收藏选区”加入候选。标注自动保存至本机 annotations。选择任意面板及导出格式，图片按原像素裁切，另附色标、标尺、参数和图注。矩形外接框图与多边形内逐点表范围不同。探索文件单独命名，正式结果请使用论文模式。</p>'))
}
