"""Render the saved clusterProfiler results. Run with Python and matplotlib."""
import csv, math, textwrap
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle
root=Path(__file__).resolve().parents[1]
out=root/'figures'
out.mkdir(exist_ok=True)
mpl.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans','axes.unicode_minus':False})
ink='#112F45'; meta='#496478'; soft='#DCE6EA'; deep='#046A68'; warm='#C04B2D'; blue='#6E91AB'
def load(k):
 with (root/'results'/(k+'.csv')).open(encoding='utf-8-sig') as f: return list(csv.DictReader(f))
info={(d['step'],d['category']):d for d in load('summary')}
def pval(v):
 p=float(v)
 return f'{p:.2e}' if p<0.0001 else f'{p:.5f}'
def plot(k,step,no):
 rows=load(step+'_'+k+'_all')
 m=info[step,k]; n=int(m['mapped_genes']); N=int(m['mapped_background'])
 passed=int(m['passed_default']); cc=k=='CC' and step=='step1'
 assert len(rows)==int(m['tested']) and sum(r['passed_default']=='TRUE' for r in rows)==passed
 rows=rows[:20]
 if cc:assert len({frozenset(r['gene_symbols'].split('/')) for r in rows[:4]})==1
 title={'BP':'GO biological process','CC':'GO cellular component','MF':'GO molecular function','KEGG':'KEGG pathways'}[k]
 height=14.6
 fig=plt.figure(figsize=(11.2,height),facecolor='white')
 ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,1120),ylim=(height*100,0));ax.axis('off')
 def txt(x,y,t,size=10,c=ink,w='normal',ha='left',**kw):
  return ax.text(x,y,t,ha=ha,va='center',fontsize=size,color=c,fontweight=w,linespacing=1.12,**kw)
 def line(x1,x2,y,c=soft,lw=.72,**kw): ax.plot([x1,x2],[y,y],c=c,lw=lw,**kw)
 txt(37,36,'01    /    GENES PASSING ALL EIGHT TECHNICAL FILTERS' if step=='step1' else '02    /    LOWER LOCAL EXCESS NEAR INJURED PROXIMAL TUBULES IN BOTH COHORTS',9.2,deep,'bold')
 txt(1081,36,f'{no:02d}   /   08',9.2,meta,'bold','right')
 txt(36,84,title,23,ink,'bold')
 txt(38,128,f'{m["input_genes"]} candidates from {m["background"]} genes     ·     {n} candidates and {N} background genes annotated     ·     {int(m["tested"]):,} terms tested',10.6,meta)
 txt(38,166,(f'{passed} terms passed the default filters' if passed else 'No terms passed the default filters'),11.5,deep if passed else ink,'bold')
 txt(1081,166,'Top 20 by unadjusted P   ·   descriptive ranking',10.2,meta,ha='right')
 line(38,1081,194)
 left=418; right=744
 stop=math.ceil((max(int(r['Count'])/int(info[t,k]['mapped_genes']) for t in ['step1','step2'] for r in load(t+'_'+k+'_all')[:20])-.00001)*10)/10
 tick=.1 if stop>.3 else .05
 top=264; end=height*100-168; pitch=(end-top)/len(rows)
 if cc:
  ax.add_patch(Rectangle((36,top),1047,4*pitch,facecolor='#EAF5F2',edgecolor='none',zorder=-4))
  ax.add_patch(Rectangle((36,top),4,4*pitch,facecolor=deep,edgecolor='none'))
 txt(46,222,'Term' if k!='KEGG' else 'Pathway',10,ink,'bold')
 txt((left+right)/2,218,'Gene ratio',10,ink,'bold','center')
 for x,label in [(813,'Hits'),(924,'Raw P'),(1072,'BH-adjusted P')]:txt(x,222,label,9.6,ink,'bold','right')
 for j in range(round(stop/tick)+1):
  x=left+j*tick/stop*(right-left); txt(x,246,f'{j*tick:.0%}',8.5,meta,ha='center')
  ax.plot([x,x],[top,end],color=soft,lw=.75,zorder=-1)
 for i,r in enumerate(rows):
  y=top+pitch*(i+.5); positive=r["passed_default"]=="TRUE"
  line(38,1081,top+pitch*i,('#8CA6AE' if i==passed and cc else '#D7E4E7' if cc and i<4 else '#E6ECEF'),.95 if i==passed and cc else .55,zorder=-1)
  desc=r['Description']; desc=desc[0].upper()+desc[1:]
  wrapped=textwrap.fill(desc,44,break_on_hyphens=False,break_long_words=False)
  txt(46,y,wrapped,9.6 if len(wrapped.splitlines())<3 else 8.4,ink)
  count=int(r['Count']); x=left+count/n/stop*(right-left)
  ax.scatter(x,y,s=count*4.15,c=warm if positive else blue,linewidths=.5,edgecolor='#9E3B22' if positive else '#486D89',zorder=2)
  txt(813,y,str(count),10,ink,ha='right')
  txt(924,y,pval(r['pvalue']),9.6,meta,ha='right')
  txt(1072,y,pval(r['p.adjust']),9.8,warm if positive else ink,'bold' if positive else 'normal','right')
 line(38,1081,end)
 ax.scatter([47,220],[end+32]*2,s=65,c=[warm,blue])
 txt(64,end+32,'Passed filters',9.6,ink)
 txt(237,end+32,'Did not pass',9.6,ink)
 txt(1081,end+32,f'Bubble area = hit count      ·      Gene ratio = hits / {n}',9.6,meta,ha='right')
 if cc:
  txt(38,end+76,'The four shaded GO terms share exactly the same genes in this panel.',10.6,deep,'bold')
  txt(38,end+106,'All four include 101 of 201 annotated candidates (including GPX3) and 243 of 955 annotated background genes.',10,ink)
 else:
  txt(38,end+76,'No term in this ranking passed the default filters.' if not passed else 'Only terms marked in orange passed the default filters.',10.6,ink,'bold')
  txt(38,end+106,'The full set of tested terms was used for Benjamini–Hochberg adjustment before selecting the rows shown.',10,meta)
 return fig
def overview():
 fig=plt.figure(figsize=(11.2,9.25),facecolor='white')
 ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,1120),ylim=(925,0));ax.axis('off')
 def txt(x,y,t,size=11,c=ink,w='normal',ha='left'):
  ax.text(x,y,t,ha=ha,va='center',fontsize=size,color=c,fontweight=w)
 def line(y):ax.plot([42,1078],[y,y],color=soft,lw=.9)
 txt(42,44,'KIDNEY SPATIAL TRANSCRIPTOMICS     /     CALGARY + EDINBURGH',10,deep,'bold')
 txt(40,98,'Exosome annotation is enriched at the first step',22,ink,'bold')
 txt(42,144,'GO cellular component     ·     Extracellular exosome (GO:0070062)     ·     GPX3 is present in both gene sets.',11,meta)
 z=[r for r in load('CC_vesicle_terms') if r['ID']=='GO:0070062']
 assert [r['step'] for r in z]==['step1','step2'] and all('GPX3' in r['gene_symbols'].split('/') for r in z)
 line(176)
 for i,(label,r) in enumerate(zip(['All eight technical filters passed','Lower local excess near injured tubules in both cohorts'],z)):
  y=214+i*161
  txt(42,y,'0'+str(i+1),12,deep,'bold')
  txt(88,y,label,12.1,ink,'bold')
  txt(1076,y,f"{float(r['FoldEnrichment']):.2f}×    ·    BH P = {float(r['p.adjust']):.3g}",11.5,warm if i==0 else meta,'bold','right')
  for j,key in enumerate(['GeneRatio','BgRatio']):
   a,b=map(int,r[key].split('/'));t=y+48+j*38
   txt(88,t,['Candidates','Background'][j],10.8,meta)
   ax.add_patch(Rectangle((245,t-9),580,18,fc='#EDF2F5'))
   ax.add_patch(Rectangle((245,t-9),580*(a/b)/.6,18,fc=[deep,'#9AB3C6'][j]))
   txt(1069,t,f'{a} / {b}     ({100*a/b:.1f}%)',11,ink,'bold' if j==0 else 'normal','right')
  line(y+122)
 txt(42,551,'Terms passing the default filters',15,ink,'bold')
 txt(1078,551,'Passed / tested',10,meta,'bold','right')
 for x,t in [(398,'GO BP'),(606,'GO CC'),(813,'GO MF'),(1070,'KEGG')]:txt(x,600,t,10.8,meta,'bold','right')
 for i,step in enumerate(['step1','step2']):
  y=646+i*53
  ax.add_patch(Rectangle((42,y-24),1036,48,fc=['#EAF5F2','#F2F5F8'][i]))
  txt(53,y,['01    203 of 960','02      92 of 203'][i],11.5,ink,'bold')
  for x,k in zip([398,606,813,1070],['BP','CC','MF','KEGG']):
   r=info[step,k];txt(x,y,f"{r['passed_default']} / {int(r['tested']):,}",11.6,deep if not i else meta,'bold','right')
 txt(42,766,'Interpretation',11.6,deep,'bold')
 txt(42,803,'Four nested GO terms share the same genes. They count as four terms but describe one annotation pattern.',10.8)
 txt(42,837,'The second step tests for additional over-representation within the 203 genes. It does not test depletion.',10.8)
 txt(42,871,'Bars show percentages among annotated genes on a common 0–60% scale. Backgrounds include candidates.',10.3,meta)
 return fig
with PdfPages(root/'GO_KEGG_two_steps.pdf') as pdf:
 f=overview();pdf.savefig(f);f.savefig(out/'overview.png',dpi=220);f.savefig(out/'overview.pdf');plt.close(f)
 for i,step in enumerate(['step1','step2']):
  for j,k in enumerate(['CC','BP','MF','KEGG']):
   f=plot(k,step,4*i+j+1);pdf.savefig(f)
   f.savefig(out/(step+'_'+k+'.png'),dpi=300)
   f.savefig(out/(step+'_'+k+'.pdf'))
   plt.close(f)
