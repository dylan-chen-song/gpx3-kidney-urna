const {chromium}=require('playwright'),fs=require('fs'),assert=require('assert/strict'),{spawn}=require('child_process')
;(async()=>{
 const child=spawn('/usr/bin/python3',['src/local.py','--parent',String(process.pid)],{stdio:['ignore','pipe','inherit']})
 const url=await new Promise(resolve=>child.stdout.once('data',d=>resolve(String(d).trim())))
 const b=await chromium.launch(),page=await b.newPage({viewport:{width:1600,height:940}}),errors=[]
 try{
 page.on('pageerror',e=>{console.error(e);errors.push(String(e))})
 await page.goto(url);await page.waitForFunction(()=>ready&&!saving&&!frame)
 const notes=await page.evaluate(()=>[...db.notes].sort((a,b)=>a.created.localeCompare(b.created)))
 assert.equal(notes.length,6)
 let records=[]
 for(let n of notes.filter(n=>['1A_066','4A_067'].includes(n.key))){
  let result=await page.evaluate(async n=>{
   await go(n.key);sel=n.id;renderNotes();paper();prepareMenu()
   $('crop').value='selection';$('outD').checked=false
   for(let k of 'ABC')$('out'+k).checked=$('dots'+k).checked=true
   $('outroi').checked=false;$('paint').value='r2';$('png').checked=true;$('pdf').checked=$('tiff').checked=false
   let all=within(n.v);if(all.length!==n.stats.total||!ready||!paperMode||!val('mask')||!val('lines')||val('channel')!=='optical')throw Error('ROI verification failed')
   pts=all
   let r=await exportFigure();return {id:n.id,key:n.key,r,counts:formalStats(all)}
  },n)
  assert(result.r?.name.includes('_ABC_paper_'));records.push(result);console.log(n.key,n.id.slice(0,8),result.r.size,result.counts.total)
 }
 assert.equal(errors.length,0);fs.writeFileSync('batch.json',JSON.stringify(records,null,2))
 } finally{await b.close();child.kill()}
})().catch(e=>{console.error(e);process.exit(1)})
