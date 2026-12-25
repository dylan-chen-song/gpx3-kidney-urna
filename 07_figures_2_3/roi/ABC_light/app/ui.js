'use strict';
const $=id=>document.getElementById(id),N=4256,PX=.120280945,can=Array.from('ABCD',$),fmt=n=>n==null?'—':n.toLocaleString('en-US'),pct=(a,b)=>b?(a/b*100).toFixed(2)+'%':'—',esc=s=>String(s).replace(/[&<>"']/g,x=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[x])),clone=x=>JSON.parse(JSON.stringify(x));
const names=['已指派','细胞样 · Cell-like','未达阈值 · Other','不可评分','未指派'],colors=['#c3adff','#39f5eb','#ff952f','#ff5294','#ff952f'],sym=['圆环','菱形','实心圆','叉号','实心圆'],cats=['assigned','cell','other','unscored','outside'];
const channelNames={optical:'原始 CellComposite（非预染通道）',membrane:'预染 CD298/B2M · 已配准',dapi:'预染 DAPI · 已配准'};
window.addEventListener('error',e=>{document.body.dataset.err=String(e.message);toast('绘图错误 · '+e.message,true)})
let index,fields,db,rev,field,pts=[],images,paths,mode='pan',size=0,mouse=null,drag=null,poly=[],sel=null,undo=[],view={x:N/2,y:N/2,z:1},seq=0,frame,toastId,pending=false,saving=false,busy=false,descending=false,starOnly=false,results=[],ready=false;
const active=()=>db.notes.find(n=>n.id===sel&&n.key===field.key),notes=()=>db.notes.filter(n=>n.key===field.key);
const ids=['channel','r2','points','filter','radius','opacity','mask','alpha','lines','roi','c0','c1','c2','c3','c4','dotsA','dotsB','dotsC','dotsD'];
const val=id=>$(id).type=='checkbox'?$(id).checked:$(id).type=='range'?+$(id).value:$(id).value;
const layers=()=>({...Object.fromEntries(ids.map(id=>[id,val(id)])),threshold:cutoff,rule:rule,paper:paperMode});
const visible=(p,l)=>l.points&&(l.filter==='all'||(l.filter==='in')===!!p[2])&&l['c'+(p[2]?0:l.r2?currentCode(p,l):4)];
function toast(s,err=false){clearTimeout(toastId);$('toast').textContent=s;$('toast').classList.toggle('error',err);$('toast').hidden=false;toastId=setTimeout(()=>$('toast').hidden=true,err?8500:3200)}
async function get(p){let r=await fetch(p);if(!r.ok)throw Error('读取失败 '+p);return r.json()}
async function post(p,b){let r=await fetch(p,{method:'POST',headers:{'X-Studio':'1'},body:b}),a=await r.json();if(!r.ok)throw Error(a.error);return a}
async function save(){
 pending=true;if(saving)return;saving=true;$('save').textContent='正在保存…'
 try{while(pending){pending=false;rev=(await post('notes',JSON.stringify({db,rev}))).rev}$('save').textContent='✓ 已保存到本机'}
 catch(e){pending=true;$('save').textContent='保存失败，请导出 JSON';toast(e.message,true)}finally{saving=false}
}
function seen(type){if(!field)return;let s=db.seen[field.key]??={};if(!s[type]){s[type]=new Date().toISOString();save()}}
function getStats(ps,l=layers()){let s={total:ps.length,assigned:0,outside:0,cell:0,other:0,unscored:0,visible:0};for(let p of ps){s[cats[currentCode(p,l)||0]]++;if(!p[2])s.outside++;if(visible(p,l))s.visible++}return s}
function inPoly(p,vs){let x=p[0],y=p[1],inside=false;for(let i=0,j=vs.length-1;i<vs.length;j=i++){
 let [a,b]=vs[j],[c,d]=vs[i];if(Math.abs((c-a)*(y-b)-(d-b)*(x-a))<1e-6&&x>=Math.min(a,c)&&x<=Math.max(a,c)&&y>=Math.min(b,d)&&y<=Math.max(b,d))return true;
 if((b>y)!=(d>y)&&x<(c-a)*(y-b)/(d-b)+a)inside=!inside
}return inside}
function within(vs){return pts.filter(p=>inPoly(p,vs))}
function statsTable(a,b,label='整幅',second='选区'){
 let keys=[['total','全部'],['visible','当前可见'],['assigned','已指派'],['outside','未指派'],...(val('r2')?[['cell','细胞样'],['other','Other'],['unscored','不可评分'],['ratio','Other / 未指派']]:[])];
 function num(v,k){return !v?'—':k==='ratio'?pct(v.other,v.outside):fmt(v[k])}
 return '<table><thead><tr><th>GPX3</th><th>'+label+'</th>'+(second?'<th>'+second+'</th>':'')+'</tr></thead><tbody>'+keys.filter(([k])=>k!=='visible'||'visible'in a).map(([k,n])=>'<tr><td>'+n+'</td><td>'+num(a,k)+'</td>'+(second?'<td>'+num(b,k)+'</td>':'')+'</tr>').join('')+'</tbody></table>'
}
function renderStats(){
 if(!field)return;let n=active(),l=layers(),s=getStats(pts,l),local=n?getStats(within(n.v),l):null;
 $('stats').innerHTML=statsTable(s,local);$('roiStats').innerHTML=local?statsTable(local,null,'选区',''):'';
 let g=index.groups.find(x=>x.pkg===field.pkg&&x.sample===field.sample)
 $('groupStats').innerHTML='<p class="small">'+esc(field.sample)+' · '+g.fields+' 个视野</p>'+statsTable(g,null,'整组','')+(l.r2?'<p class="small">已指派转录本加权 Q10　'+field.threshold.toFixed(5)+'</p>':'')
 for(let i=0;i<5;i++){$('orig'+i).textContent=fmt(field[cats[i]]);$('count'+i).textContent=fmt(s[cats[i]]);$('lg'+i).hidden=i>0&&(i===4?l.r2:!l.r2)}
 for(let id of ['opacity','radius','alpha'])$(id).nextElementSibling.textContent=val(id)+(id=='radius'?' px':'%')
 $('star').classList.toggle('on',db.stars.includes(field.key));$('star').textContent=db.stars.includes(field.key)?'★ 已收藏':'☆ 收藏';
 $('source').textContent=channelNames[l.channel];$('expRows').disabled=!n;updateBadge();syncRail()
}
function rect(x,y,a,b){return [[x,y],[a,y],[a,b],[x,b]]}
function bounds(v){let x=v.map(p=>p[0]),y=v.map(p=>p[1]),x0=Math.min(...x),y0=Math.min(...y);return [x0,y0,Math.max(...x)-x0,Math.max(...y)-y0]}
function viewport(){let w=N/view.z;return [view.x-w/2,view.y-w/2,w,w]}
const clamp=(a,min,max)=>Math.min(max,Math.max(a,min));
function limit(){view.z=clamp(view.z,1,128);let h=N/view.z/2;view.x=clamp(view.x,h,N-h);view.y=clamp(view.y,h,N-h)}
function zoom(f,p=[view.x,view.y]){let z=clamp(view.z*f,1,128);view.x=p[0]+(view.x-p[0])*view.z/z;view.y=p[1]+(view.y-p[1])*view.z/z;view.z=z;limit();draw()}
function fit(){mouse=null;view={x:N/2,y:N/2,z:1};draw()}
function resize(){
 $('popover').hidden=true;let pair=$('pair'),v=val('layout'),columns=Math.min(2,v.length),rows=v.length===4?2:1
 let free=pair.clientHeight-6-(rows-1)*8
 size=Math.max(100,Math.floor(Math.min((pair.clientWidth-24-14*(columns-1))/columns,free/rows-54)))
 pair.style.gridTemplateColumns='repeat('+columns+', '+size+'px)';pair.style.gridTemplateRows='repeat('+rows+', '+(size+54)+'px)'
 for(let c of can){c.parentNode.hidden=!v.includes(c.id);c.style.width=c.style.height=size+'px';let side=Math.round(size*Math.min(devicePixelRatio||1,2.5));if(c.width!==side||c.height!==side)c.width=c.height=side}
 draw()
}
function dot(c,x,y,r,t){
 c.beginPath();c.strokeStyle='#071221';c.fillStyle=colors[t];c.lineWidth=Math.max(.75,.34*r);
 if(t===1){let a=r*1.22;c.moveTo(x,y-a);c.lineTo(x+a,y);c.lineTo(x,y+a);c.lineTo(x-a,y);c.closePath()}
 else if(t===3){r*=1.35;c.moveTo(x-r,y-r);c.lineTo(x+r,y+r);c.moveTo(x+r,y-r);c.lineTo(x-r,y+r);c.lineWidth=r*.96;c.stroke();c.strokeStyle=colors[t];c.lineWidth=r*.58;c.stroke();return}
 else c.arc(x,y,r,0,Math.PI*2);
 if(t===0){c.lineWidth=r*.94;c.stroke();c.strokeStyle=colors[0];c.lineWidth=r*.56;c.stroke()}else{c.fill();c.stroke()}
}
function scaleBar(w){let max=w*PX*.235;return [100,50,25,20,10,5,2,1,.5,.2,.1].find(x=>x<=max)||.1}
function barPosition(box,l,W,H,u){
 let [x0,y0,w]=box,k=W/w,length=scaleBar(w)/PX*k
 let positions=[[W-19*u-length/2,H-19*u],[19*u+length/2,H-19*u],[W-19*u-length/2,46*u],[W/2,H-19*u]]
 let best=positions[0],score=Infinity
 for(let pair of positions){
  let [a,b]=pair,n=0
  for(let p of pts)if(visible(p,l)&&Math.abs((p[0]+.5-x0)*k-a)<length/2+(l.radius+6)*u&&Math.abs((p[1]+.5-y0)*k-b+9*u)<(l.radius+16)*u)n++
  if(n<score){best=pair;score=n}if(n===0)break
 }
 return best
}
function render(c,side,box,l,out=false){
 let [x0,y0,w,h]=box,W=out?l.W:c.canvas.width,H=out?l.H:c.canvas.height,k=W/w,u=out?Math.max(.53,Math.min(W,H)/660):W/size;
 l={...l,points:l.points && l['dots'+'ABCD'[side]]};
 if(!images||!size)return;
 c.save();c.clearRect(0,0,W,H);c.fillStyle='#09101f';c.fillRect(0,0,W,H);c.imageSmoothingQuality='high';
 c.save();c.scale(k,k);c.translate(-x0,-y0)
 if(side===0){let [dx,dy]=l.channel=='optical'?[0,0]:field.shift;c.drawImage(images[l.channel],dx,dy,N,N);if(l.mask){c.globalAlpha=l.alpha/100;c.drawImage(images.outline,0,0,N,N)}}
 else if(side===1){c.drawImage(images.density,0,0,N,N);if(l.lines){c.lineWidth=Math.max(.45,.56*u/k);c.strokeStyle='#dcf2f5';c.globalAlpha=.42;for(let path of paths)c.stroke(path)}}
 else{c.imageSmoothingEnabled=false;let v=171*3/PX;c.drawImage(side===2?cosLayer:classLayer,.5,.5,v,v)}
 c.restore()
 if(l.points){c.save();c.globalAlpha=l.opacity/100;for(let p of pts){if(!visible(p,l))continue;let x=(p[0]+.5-x0)*k,y=(p[1]+.5-y0)*k;if(x< -14*u||x>W+14*u||y< -14*u||y>H+14*u)continue;dot(c,x,y,l.radius*u*(out?1:Math.min(1,size/495+.08)),p[2]?0:l.r2?currentCode(p,l):4)}c.restore()}
 function outline(v,chosen,draft){if(!v.length)return;c.save();c.beginPath();v.forEach(([x,y],i)=>c[i?'lineTo':'moveTo']((x+.5-x0)*k,(y+.5-y0)*k));if(!draft||mode=='rect')c.closePath();c.lineJoin='round';c.lineWidth=3*u;c.strokeStyle='#081821a0';c.stroke();c.strokeStyle=chosen?'#ffdf65':'#fcfcfa';c.lineWidth=1.6*u;if(draft)c.setLineDash([6*u,4*u]);c.stroke();c.restore()}
 if(l.roi)for(let n of notes())outline(n.v,n.id===sel,false)
 if(!out){
  if(mode==='rect'&&drag&&mouse)outline(rect(...drag.p,...mouse),true,true);
  if(mode==='poly'&&poly.length)outline(mouse?[...poly,mouse]:poly,true,true);
  if(mouse){let x=(mouse[0]+.5-x0)*k,y=(mouse[1]+.5-y0)*k;c.save();c.beginPath();c.moveTo(x,0);c.lineTo(x,H);c.moveTo(0,y);c.lineTo(W,y);c.strokeStyle='#ffffff9c';c.lineWidth=u*.8;c.setLineDash([4*u,4*u]);c.stroke();c.restore()}
 }
 let um=scaleBar(w),length=um/PX*k;c.save();c.shadowColor='black';c.shadowBlur=4*u;c.shadowOffsetY=u;c.fillStyle='#fff';c.font='600 '+(12*u)+'px -apple-system, sans-serif';c.textAlign='center';let [bx,by]=out?barPosition(box,l,W,H,u):[W-19*u-length/2,H-19*u];c.fillText(um+' μm',bx,by-7*u);c.fillRect(bx-length/2,by,length,3*u);
 if(out){c.textAlign='left';c.font='bold '+(24*u)+'px Arial';c.fillText('ABCD'[side],15*u,34*u)}
 c.restore();c.restore();if(!out)c.canvas.dataset.painted=field.key
}
function draw(){if(!frame)frame=setTimeout(paintView,12)}
function paintView(){clearTimeout(frame);frame=0;if(!ready)return;let l=layers();if(!images?.[l.channel])return;can.forEach((c,i)=>!c.parentNode.hidden&&render(c.getContext('2d'),i,viewport(),l));$('zoom').value=view.z.toFixed(1)+'×'}
function img(path){let im=new Image();im.src=path;return im.decode().then(()=>im)}
async function go(key){
 let next=fields.find(f=>f.key===key);if(!next||busy)return;let token=++seq;ready=false;$('channel').disabled=true;$('loading').hidden=false;$('loading').textContent='正在加载 '+key+' …';$('popover').hidden=true;mouse=drag=null;poly=[];sel=null;tool('pan');$('summary').open=false;
 let path='data/'+key+'/';try{
 let ch=val('channel');let [p,a,b,m,lines,extra,rawGrid,rawMask]=await Promise.all([get(path+'points.json'),img(path+'optical.jpg'),img(path+'density.jpg'),img(path+'outline.png'),get(path+'lines.json'),ch==='optical'?null:img(path+ch+'.'+next.ext),binary(path+'grid.bin'),binary(path+'labels.rle')])
 if(token!==seq)return;if(p.length!==next.total||a.width!==N||m.height!==N||b.width!==2128)throw Error('数据或尺寸不匹配');
 pts=p;images={optical:a,density:b,outline:m};if(extra)images[ch]=extra;paths=lines.map(s=>new Path2D(s));field=next;setupGrid(rawGrid,rawMask);ready=true;$('channel').disabled=false;
 $('key').textContent=key;$('unit').textContent=field.sample;$('loading').hidden=true;$('xy').textContent='原图坐标 · 像素';if(val('r2')&&val('points'))seen('classification');filterList();fit();renderNotes();renderStats();resize();paintView()
 }catch(e){if(token===seq)$('loading').textContent=key+' 加载失败 · '+e.message;throw e}
}
function metric(f){return val('order')==='ratio'?f.other/f.outside:val('order')==='frac'?f.other/f.total:f[val('order')]}
function filterList(){
 let q=val('query').toLowerCase().trim().replace(/^f(?=\d)/,'').replace(/_f(?=\d)/,'_')
 results=fields.filter(f=>(!val('slide')||f.slide===val('slide'))&&(!val('sample')||f.sample===val('sample'))&&(!starOnly||db.stars.includes(f.key))&&[f.key,f.sample,String(f.fov)].some(t=>t.toLowerCase().includes(q)))
 results.sort((a,b)=>(descending?-1:1)*(val('order')==='key'?a.key.localeCompare(b.key):metric(a)-metric(b))||a.key.localeCompare(b.key))
 let i=results.indexOf(field);$('browse').textContent=(i<0?'—':i+1)+' / '+results.length+' 视野 ▾';$('prev').disabled=i<=0;$('next').disabled=!results.length||i===results.length-1;$('direction').textContent=descending?'↓':'↑';$('onlyStar').classList.toggle('on',starOnly);renderRail()
}
function step(n){let i=results.indexOf(field);if(results[i+n])go(results[i+n].key)}
function modal(title,html){$('dialog').classList.remove('wideModal');$('title').textContent=title;$('content').innerHTML=html;$('dialog').showModal();$('content').scrollTop=0}
function browse(){
 modal('视野列表 · '+results.length+' 个视野',results.length?'<table><thead><tr>'+['视野','样本组','全部','未指派','Other','占未指派','占全部','细胞样','不可评分'].map(x=>'<th>'+x+'</th>').join('')+'</tr></thead><tbody>'+results.map(f=>'<tr data-key="'+f.key+'" class="'+(field===f?'chosen':'')+'">'+[f.key+(db.stars.includes(f.key)?' ★':''),esc(f.sample),f.total,f.outside,f.other,pct(f.other,f.outside),pct(f.other,f.total),f.cell,f.unscored].map(s=>'<td>'+s+'</td>').join('')+'</tr>').join('')+'</tbody></table>':'没有匹配的视野，请调整筛选条件。')
 for(let e of $('content').querySelectorAll('tr[data-key]'))e.onclick=()=>{$('dialog').close();go(e.dataset.key)}
}
function tool(m){mode=m;poly=[];drag=null;for(let id of ['pan','rect','poly'])$(id).classList.toggle('on',id===m);$('finish').hidden=m!=='poly';$('hint').textContent={pan:'滚轮缩放 · 拖动平移 · 单击查看点',rect:'拖动绘制矩形 · Esc 取消',poly:'逐点单击 · 双击或回车完成 · Esc 取消'}[m];draw()}
function tab(edit){$('notes').hidden=!edit;$('layers').hidden=edit;$('noteTab').classList.toggle('active',edit);$('layerTab').classList.toggle('active',!edit)}
function renderNotes(){
 $('nc').textContent=notes().length;$('list').replaceChildren()
 for(let n of notes()){let b=document.createElement('button');b.textContent=(n.favorite?'★ ':'')+(n.shape==='rect'?'▭ ':'◇ ')+n.category+' · '+n.stats.total+' 点';b.title=n.memo;b.classList.toggle('on',sel===n.id);b.onclick=()=>{sel=n.id;renderNotes();locate()};$('list').append(b)}
 if(!notes().length)$('list').innerHTML='<p class="small">选择矩形或多边形，在任一图上绘制选区。</p>';
 let n=active();$('edit').hidden=!n;if(n){$('pin').textContent=n.favorite?'★ 已收藏':'☆ 收藏选区';$('pin').classList.toggle('on',!!n.favorite);$('category').value=n.category;$('memo').value=n.memo}renderStats();draw()
}
function backup(){undo.push({notes:clone(db.notes),sel,key:field.key});if(undo.length>50)undo.shift()}
function add(v){
 let [x,y,w,h]=bounds(v);if(w<1||h<1||Math.abs(v.reduce((a,[x,y],i)=>{let p=v[(i+1)%v.length];return a+x*p[1]-y*p[0]},0))<2)return toast('请绘制有效选区',true)
 backup();sel=crypto.randomUUID();let n={id:sel,key:field.key,pkg:field.pkg,fov:field.fov,sample:field.sample,shape:mode,v,favorite:false,formalStats:formalStats(within(v)),category:'论文候选',memo:'',created:new Date().toISOString(),layers:layers(),view:clone(view),seenBefore:clone(db.seen[field.key]||{}),stats:getStats(within(v))}
 db.notes.push(n);$('roi').checked=true;tool('pan');tab(true);renderNotes();save()
}
function finish(){if(poly.length<3)return toast('多边形至少需要三个顶点');add(poly.slice())}
function locate(){let n=active();if(!n)return;let [x,y,w,h]=bounds(n.v);view={x:x+w/2+.5,y:y+h/2+.5,z:N/(Math.max(w,h)*1.18)};limit();draw()}
function info(p,e){
 let d=(q)=>Math.hypot(p[0]-q[0],p[1]-q[1]),l=layers(),a=pts.filter(q=>visible(q,l)&&d(q)<(l.radius+5)*N/view.z/size).sort((x,y)=>d(x)-d(y))
 let pop=$('popover');if(!a.length){pop.hidden=true;return}
 let same=pts.filter(q=>q[0]===a[0][0]&&q[1]===a[0][1]&&visible(q,l)),j=0
 function show(){let [x,y,assigned,r,row,id]=same[j];pop.innerHTML='<div class="row"><h3>'+field.key+' · GPX3</h3><button id="xpop">×</button></div><p>原图坐标　('+x+', '+y+') px<br>来源　'+field.pkg+' / 行 '+row+'<br>掩膜　'+(assigned?'已指派 · 细胞 '+id:'未指派')+'<br>正式　'+shortName(r)+'　当前　'+shortName(currentCode(same[j],l))+'<br>点位余弦　'+simText(same[j][6])+'</p><div class="row"><span>同坐标可见记录 '+(j+1)+' / '+same.length+'</span>'+(same.length>1?'<button id="cycle">下一条</button>':'')+'</div>';if($('cycle'))$('cycle').onclick=()=>{j=(j+1)%same.length;show()};$('xpop').onclick=()=>pop.hidden=true}
 show();pop.hidden=false;pop.style.left=clamp(e.clientX+12,8,innerWidth-290)+'px';pop.style.top=clamp(e.clientY+12,8,innerHeight-pop.offsetHeight-8)+'px'
}
function bindCanvas(c){
 const point=(e)=>{let b=c.getBoundingClientRect(),[x,y,w]=viewport();return [clamp(x+(e.clientX-b.left)*w/b.width-.5,0,N-1),clamp(y+(e.clientY-b.top)*w/b.height-.5,0,N-1)]}
 c.onwheel=e=>{e.preventDefault();if(!ready||drag||busy)return;let p=point(e);zoom(Math.exp(-clamp(e.deltaY,-200,200)*.004),p.map(x=>x+.5));mouse=point(e);inspect(mouse);draw()};c.oncontextmenu=e=>e.preventDefault()
 c.onpointerdown=e=>{if(!ready||busy||e.button!==0)return;c.setPointerCapture(e.pointerId);$('popover').hidden=true;mouse=point(e);drag={p:mouse,x:e.clientX,y:e.clientY,v:clone(view)};draw()}
 c.onpointermove=e=>{if(!ready||busy)return;if(drag&&mode==='pan'){view.x=drag.v.x-(e.clientX-drag.x)*N/size/view.z;view.y=drag.v.y-(e.clientY-drag.y)*N/size/view.z;limit()}
 mouse=point(e);$('xy').textContent='X '+Math.round(mouse[0])+'　Y '+Math.round(mouse[1])+' px';inspect(mouse);draw()}
 c.onpointerup=e=>{if(!drag)return;let p=point(e),d=drag;drag=null;
 if(mode==='rect')add(rect(...d.p,...p))
 else if(mode==='poly'){if(!poly.length||Math.hypot(...p.map((v,i)=>v-poly.at(-1)[i]))>1)poly.push(p)}
 else if(Math.hypot(e.clientX-d.x,e.clientY-d.y)<4)info(p,e);draw()}
 c.ondblclick=()=>{if(mode==='poly')finish()};c.onpointercancel=()=>{drag=null;draw()};c.onpointerleave=()=>{if(!drag){mouse=null;draw()}}
}
function stamp(){return new Date().toISOString().replace(/[^0-9]/g,'')}
async function put(name,data){return (await post('export/'+name,data)).name}
function csv(rows){
 const quote=v=>'"'+String(typeof v==='object'&&v!==null?JSON.stringify(v):v??'').replaceAll('"','""')+'"';
 return '\ufeff'+rows.map(a=>a.map(quote).join(',')).join('\r\n')
}
function parseCsv(t){let rows=[],a=[],v='',q=false;t=t.replace(/^\ufeff/,'');for(let i=0;i<t.length;i++){let c=t[i];if(c==='"'){if(q&&t[i+1]==='"'){v+='"';i++}else q=!q}else if(!q&&c===','){a.push(v);v=''}else if(!q&&(c==='\n'||c==='\r')){if(c==='\r'&&t[i+1]==='\n')i++;a.push(v);rows.push(a);a=[];v=''}else v+=c}if(q)throw Error('CSV 引号未配对');if(a.length||v)rows.push([...a,v]);return rows}
const columns=['favorite','formalStats','id','key','pkg','fov','sample','shape','v','category','memo','created','layers','view','seenBefore','stats','seenNow','total','assigned','outside','cell','other','unscored','visible']
async function exportNotes(kind){
 let rows=db.notes.map(n=>({...n,...n.stats,seenNow:db.seen[n.key]}));
 await put('GPX3_notes_'+stamp()+'.'+kind,kind==='csv'?csv([columns,...rows.map(n=>columns.map(k=>n[k]))]):JSON.stringify(db,null,2));toast('已导出 '+rows.length+' 条标注')
}
async function importNotes(file){
 if(!file)return;let t=await file.text(),obj
 if(file.name.toLowerCase().endsWith('.csv')){let [h,...rows]=parseCsv(t);obj={schema:1,notes:rows.map(r=>Object.fromEntries(h.map((k,i)=>[k,k==='favorite'?r[i]==='true':['formalStats','v','layers','view','seenBefore','stats','seenNow'].includes(k)?JSON.parse(r[i]||'{}'):r[i]])))}}
 else obj=JSON.parse(t)
 if(obj.schema!==1||!Array.isArray(obj.notes))throw Error('请选择本工具导出的标注文件')
 let map=new Map(fields.map(f=>[f.key,f])),taken=new Set(db.notes.map(n=>n.id)),extra=[],seenInfo=clone(db.seen),cache={}
 for(let n of obj.notes){
  let f=map.get(n.key);if(!f||typeof n.id!=='string'||!['rect','poly'].includes(n.shape)||!Array.isArray(n.v)||n.v.length<3||!n.v.every(p=>Array.isArray(p)&&p.length===2&&p.every(x=>Number.isFinite(x)&&x>=0&&x<N))||typeof n.memo!=='string'||typeof n.category!=='string')throw Error('选区或视野无效')
  if(taken.has(n.id))continue;taken.add(n.id)
  let points=cache[n.key]??=await get('data/'+n.key+'/points.json')
  let area=points.filter(p=>inPoly(p,n.v)),official=formalStats(area)
  extra.push({...n,pkg:f.pkg,sample:f.sample,fov:f.fov,formalStats:official,stats:n.stats?.total===area.length?n.stats:official})
  if(n.seenNow)seenInfo[n.key]={...n.seenNow,...seenInfo[n.key]}
 }
 for(let [k,v] of Object.entries(obj.seen||{}))if(map.has(k))seenInfo[k]={...v,...seenInfo[k]}
 backup();db.seen=seenInfo;db.notes.push(...extra);db.stars=[...new Set([...db.stars,...(obj.stars||[]).filter(k=>map.has(k))])];renderNotes();filterList();save();toast('已导入 '+extra.length+' 条，跳过已有 '+(obj.notes.length-extra.length)+' 条')
}
async function exportRows(region){
 if(!ready)return toast('正在加载视野');let n=active();if(region&&!n)return toast('请先选择一个选区',true)
 let a=region?within(n.v):pts,l=layers(),s=getStats(a,l),head=['key','pkg','fov','sample','row','x','y','g','e','assigned','cell_id','r2','label','visible','selection','category','memo','cosine','threshold','rule','current_r2','current_label','visible_A','visible_B','visible_C','visible_D']
 let rows=a.map(([x,y,i,t,r,c],j)=>[field.key,field.pkg,field.fov,field.sample,r,x,y,0,1-i,i,c,t,t?names[t]:'',Number(visible(a[j],l)),region?n.id:'',region?n.category:'',region?n.memo:'',a[j][6],cutoff,rule,currentCode(a[j],l),shortName(currentCode(a[j],l)),...Array.from('ABCD',z=>Number(l['dots'+z]&&visible(a[j],l)))])
 await put(field.key+(region?'_roi_':'_all_')+stamp()+'.csv',csv([head,...rows]));toast('已导出 '+s.total+' 点，其中当前可见 '+s.visible+' 点')
}
function click(id,fn){$(id).onclick=async e=>{try{await fn(e)}catch(err){toast(err.message,true);console.error(err)}}}
async function init(){
 $('legend').innerHTML=names.map((n,i)=>'<label id="lg'+i+'"><input type="checkbox" checked id="c'+i+'"><svg width="15" height="15" viewBox="0 0 16 16" style="background:#142536;border-radius:4px"><g stroke="'+colors[i]+'" fill="'+colors[i]+'">'+['<circle cx="8" cy="8" r="4" fill="none" stroke-width="2"/>','<path d="M8 3L13 8L8 13L3 8Z"/>','<circle cx="8" cy="8" r="4"/>','<path d="M4 4L12 12M4 12L12 4" stroke-width="2"/>','<circle cx="8" cy="8" r="4"/>'][i]+'</g></svg>'+n+'<span class="fnum" id="orig'+i+'"></span><span id="count'+i+'"></span></label>').join('')
 let [ix,state]=await Promise.all([get('data/index.json'),get('notes')]);index=ix;fields=ix.fields;db=state.db;rev=state.rev
 for(let s of index.slides)$('slide').add(new Option('切片 '+s.slide,s.slide))
 function samples(){let v=val('sample');$('sample').length=1;for(let n of new Set(fields.filter(f=>!val('slide')||f.slide===val('slide')).map(f=>f.sample)))$('sample').add(new Option(n,n));if([...$('sample').options].some(o=>o.value===v))$('sample').value=v}
 samples();can.forEach(bindCanvas)
 for(let id of ids)$(id).oninput=async()=>{
  if(!ready)return
  if(id==='channel'&&!images[val(id)]){
   let k=field.key,ch=val(id),token=seq;$('channel').disabled=true;$('loading').hidden=false;$('loading').textContent='正在读取预染图…'
   try{let v=await img('data/'+k+'/'+ch+'.'+field.ext);if(token!==seq)return;images[ch]=v}
   catch(e){$('channel').value='optical';toast('预染图加载失败',true)}finally{if(token===seq){$('channel').disabled=false;$('loading').hidden=true}}
  }
  if(['r2','radius','opacity','alpha'].includes(id))checkPaper();if(val('points')&&val('r2'))seen('classification');$('popover').hidden=true;renderStats();draw()}
 $('summary').ontoggle=()=>{if($('summary').open)seen('summary')}
 $('slide').onchange=()=>{samples();filterList();if(results.length)go(results[0].key)}
 $('sample').onchange=()=>{filterList();if(results.length)go(results[0].key)}
 $('query').oninput=filterList;$('query').onkeydown=e=>{if(e.key==='Enter'&&results.length)go(results[0].key)}
 $('order').onchange=()=>{descending=val('order')!=='key';filterList();if(results.length)go(results[0].key)}
 click('direction',()=>{descending=!descending;filterList();if(results.length)go(results[0].key)})
 click('onlyStar',()=>{starOnly=!starOnly;filterList();if(results.length&&!results.includes(field))go(results[0].key);if(!results.length)toast('暂无匹配的收藏')})
 click('star',()=>{let k=field.key;db.stars=db.stars.includes(k)?db.stars.filter(x=>x!==k):[...db.stars,k];renderStats();filterList();save()})
 click('browse',browse);click('prev',()=>step(-1));click('next',()=>step(1));click('close',()=>$('dialog').close())
 click('focus',()=>{let a=document.querySelector('aside');a.hidden=!a.hidden;resize()})
 click('minus',()=>zoom(.7));click('plus',()=>zoom(1.5));click('fit',fit)
 for(let id of ['rect','poly','pan'])click(id,()=>{tool(id);if(id!=='pan'&&document.querySelector('aside').hidden)document.querySelector('aside').hidden=false})
 click('finish',finish);click('locate',locate);click('noteTab',()=>tab(true));click('layerTab',()=>tab(false))
 click('del',()=>{if(!active())return;backup();db.notes=db.notes.filter(n=>n.id!==sel);sel=null;renderNotes();save();toast('已删除，可撤销')})
 click('undo',async()=>{if(poly.length){poly.pop();return draw()}let u=undo.pop();if(!u)return toast('没有可撤销的修改');db.notes=u.notes;if(u.key!==field.key)await go(u.key);sel=u.sel;renderNotes();save()})
 for(let id of ['category','memo']){$(id).onfocus=()=>{if(active())backup()};$(id).oninput=()=>{let n=active();if(!n)return;n[id]=val(id);n.modified=new Date().toISOString();save()};$(id).onchange=()=>{if(active())renderNotes()}}
 click('exports',()=>{if(!ready||busy)return;prepareMenu();$('menu').hidden=!$('menu').hidden})
 document.addEventListener('pointerdown',e=>{if(!busy&&!e.target.closest('#menu,#exports'))$('menu').hidden=true;if(!e.target.closest('#popover'))$('popover').hidden=true})
 installFinal()
 click('pointExport',()=>exportRows(true));click('expRows',()=>exportRows(true));click('expField',()=>exportRows(false))
 for(let id of ['json','csv'])click(id,()=>exportNotes(id))
 for(let id of ['folder','openDir'])click(id,()=>post('show',''))
 click('import',()=>$('file').click());$('file').onchange=async e=>{try{await importNotes(e.target.files[0])}catch(err){toast('导入失败 · '+err.message,true)}e.target.value=''}
 document.onkeydown=e=>{if(busy||$('dialog').open||e.target.matches('textarea,input,select'))return;if(e.key==='Escape'){tool('pan');$('menu').hidden=$('popover').hidden=true}if(e.key==='Enter'&&mode==='poly')finish();if(e.key==='ArrowLeft')step(-1);if(e.key==='ArrowRight')step(1);if((e.metaKey||e.ctrlKey)&&e.key==='z')$('undo').click()}
 window.addEventListener('resize',resize);new ResizeObserver(resize).observe($('pair'))
 await go('2A_010');if(!saving&&!pending)$('save').textContent='✓ 已保存到本机'
}
window.addEventListener('DOMContentLoaded',()=>init().catch(e=>{$('loading').textContent='打开失败 · '+e.message;console.error(e)}))

// Display-only transform of the decoded CellComposite, before superimposing labels or points.
function lightComposite(im) {
 const canvas=document.createElement('canvas')
 canvas.width=im.naturalWidth;canvas.height=im.naturalHeight
 const c=canvas.getContext('2d',{willReadFrequently:true})
 c.drawImage(im,0,0)
 const data=c.getImageData(0,0,canvas.width,canvas.height),p=data.data
 const L=Float64Array.from({length:256},(_,v)=>255*Math.asinh(v/10)/Math.asinh(25.5))
 for(let i=0;i<p.length;i+=4){
  let r=L[p[i]],g=L[p[i+1]],b=L[p[i+2]],white=.36*Math.max(r,g,b)
  p[i]=.64*r+white;p[i+1]=.64*g+white;p[i+2]=.64*b+white
 }
 c.putImageData(data,0,0)
 return canvas
}
