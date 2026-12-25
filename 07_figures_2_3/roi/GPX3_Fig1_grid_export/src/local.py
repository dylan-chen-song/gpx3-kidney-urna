"""Local-only read service with a capability URL, versioned notes and write-only exports."""
from pathlib import Path
from http.server import BaseHTTPRequestHandler,ThreadingHTTPServer
from urllib.parse import unquote,urlsplit
import sys,secrets,mimetypes,time,json,shutil,os,re,threading,subprocess,hashlib,tempfile
ROOT=Path(__file__).resolve().parents[1]
TEST='--test' in sys.argv
STORE=ROOT/'tests'/'sandbox' if TEST else ROOT
for v in ('annotations','exports','annotations/history'):(STORE/v).mkdir(exist_ok=True,parents=True)
workspace=STORE/'annotations/workspace.json'
lock=threading.Lock();prefix='/'+secrets.token_hex(20)+'/'
def version(b):return hashlib.sha256(b).hexdigest()
def snapshot():return workspace.read_bytes() if workspace.exists() else b'{"schema":1,"notes":[],"seen":{},"stars":[]}'
def stamp():return time.strftime('%Y%m%d_%H%M%S')+'_'+str(time.time_ns())[-9:]
class Handler(BaseHTTPRequestHandler):
 protocol_version='HTTP/1.1'
 def log_message(self,*a):pass
 def key(self):
  u=unquote(urlsplit(self.path).path)
  if self.headers.get('Host')!=address or not u.startswith(prefix) or '..' in u or '\\' in u:return '?'
  return u[len(prefix):]
 def common(self,n,typ,code=200,cache=False):
  self.send_response(code);self.send_header('Content-Length',str(n));self.send_header('Content-Type',typ)
  self.send_header('Cache-Control','private, max-age=3600' if cache else 'no-store')
  self.send_header('Referrer-Policy','no-referrer')
  self.send_header('X-Content-Type-Options','nosniff')
  self.send_header('Content-Security-Policy',"default-src 'self'; img-src 'self' blob: data:; style-src 'self' 'unsafe-inline'; frame-ancestors 'none'; object-src 'none'; base-uri 'none'")
  self.end_headers()
 def reply(self,obj,code=200):
  b=json.dumps(obj,ensure_ascii=False).encode();self.common(len(b),'application/json',code);self.wfile.write(b)
 def do_GET(self):
  k=self.key()
  if k=='notes':
   b=snapshot();return self.reply(dict(db=json.loads(b),rev=version(b)))
  if k in ('','ui.js','ui.css','final.js','final.css','index.html'):p=ROOT/'app'/(k or 'index.html')
  elif re.fullmatch(r'data/(index.json|[1-4]A_[0-9]{3}/[a-z]+\.(?:jpg|png|json|rle|bin))',k):p=ROOT/k
  else:return self.send_error(404)
  if not p.is_file() or not (p.resolve().is_relative_to(ROOT) or p.resolve().is_relative_to((ROOT/"data").resolve())):return self.send_error(404)
  self.common(p.stat().st_size,mimetypes.guess_type(p.name)[0] or 'application/octet-stream',cache=k.startswith('data/'))
  try:
   with p.open('rb') as h:shutil.copyfileobj(h,self.wfile,256*1024)
  except (BrokenPipeError,ConnectionResetError):pass
 def do_POST(self):
  k=self.key()
  if self.headers.get('Origin')!='http://'+address or self.headers.get('X-Studio')!='1':return self.send_error(403)
  n=int(self.headers.get('Content-Length','0'))
  if not 0<=n<=100*1024*1024:return self.send_error(413)
  b=self.rfile.read(n)
  try:
   with lock:
    if k=='notes':
     obj=json.loads(b);old=snapshot()
     if obj['rev']!=version(old):return self.reply({'error':'已有其他窗口保存，请刷新后重试'},409)
     doc=obj['db'];assert doc['schema']==1 and isinstance(doc['notes'],list)
     raw=json.dumps(doc,ensure_ascii=False,indent=1).encode()
     if workspace.exists() and (not list((workspace.parent/'history').glob('*.json')) or json.loads(old)['notes']!=doc['notes']):
      (workspace.parent/'history'/(stamp()+'.json')).write_bytes(old)
     tmp=workspace.with_suffix('.tmp')
     with tmp.open('wb') as h:h.write(raw);h.flush();os.fsync(h.fileno())
     tmp.replace(workspace);return self.reply({'rev':version(raw)})
    if k.startswith('tile/'):
     m=re.fullmatch(r'tile/([0-9a-f]{32})/([0-3])',k)
     if not m or not b.startswith(b'\x89PNG\r\n\x1a\n'):return self.send_error(400)
     tmp=Path(scratch.name)/m[1];tmp.mkdir(exist_ok=True);(tmp/(m[2]+'.png')).write_bytes(b)
     return self.reply({'ok':True})
    if k=='compose':
     obj=json.loads(b);name=obj['name'];token=obj['token'];formats=obj['formats']
     if not re.fullmatch('[0-9a-f]{32}',token) or not re.fullmatch('[A-Za-z0-9_-]{1,100}',name):return self.send_error(400)
     if not set(formats) or not set(formats)<=set(['png','tiff','pdf']):return self.send_error(400)
     tmp=Path(scratch.name)/token
     try:
      proc=subprocess.run([str(ROOT/'src/figure'),str(int(obj['number'])),str(int(obj['gap'])),','.join(formats)],cwd=tmp,capture_output=True,text=True,timeout=200)
      if proc.returncode:raise ValueError(proc.stderr or '原分辨率合成失败')
      size=list(map(int,proc.stdout.split()))
      meta=obj['meta'];meta['output_px']=size;meta['formats']=formats
      folder=STORE/'exports'/name
      if folder.exists():raise ValueError('文件夹已存在，请重新导出')
      staging=Path(tempfile.mkdtemp(dir=STORE/'exports',prefix='.preparing_'))
      for ext in formats:shutil.move(tmp/('figure.'+ext),staging/(name+'.'+ext))
      (staging/(name+'.json')).write_text(json.dumps(meta,ensure_ascii=False,indent=2))
      (staging/(name+'.txt')).write_text(obj['caption'])
      staging.rename(folder)
      return self.reply({'name':name,'size':size})
     finally:shutil.rmtree(tmp,ignore_errors=True)
    if k=='show':
     if not TEST:subprocess.Popen(['/usr/bin/open',str(STORE/'exports')])
     return self.reply({'ok':True})
    if re.fullmatch(r'export/[A-Za-z0-9_-]{1,90}\.(?:csv|png|json|txt)',k):
     name=k.split('/')[1];p=STORE/'exports'/name
     if p.exists():p=p.with_name(p.stem+'_'+stamp()+p.suffix)
     with p.open('xb') as h:h.write(b)
     return self.reply({'name':p.name})
   return self.send_error(404)
  except Exception as exc:return self.reply({'error':str(exc) or '文件保存失败'},400)
class Server(ThreadingHTTPServer):
 request_queue_size=64
scratch=tempfile.TemporaryDirectory(prefix='GPX3-Figure-')
server=Server(('127.0.0.1',0),Handler);address='127.0.0.1:'+str(server.server_port)
url='http://'+address+prefix
print(url,flush=True)
if '--parent' in sys.argv:
 parent=int(sys.argv[sys.argv.index('--parent')+1])
 def watch():
  while os.getppid()==parent:time.sleep(2)
  server.shutdown()
 threading.Thread(target=watch,daemon=True).start()
server.serve_forever()
