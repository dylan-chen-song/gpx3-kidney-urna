"""Figure 4, drawn from archived PT_radial, PT_panel, PT_BH960 and PT_total_check tables."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap,AsinhNorm
import pandas as pd,numpy as np
from palette import *
root=Path(__file__).resolve().parent
O=root/'inputs'; out=root/'figures';prev=root/'preview';T=root/'Figure_4_tables'
for dr in [out,prev,T]:dr.mkdir(exist_ok=True)
co=['Calgary','Edinburgh']
p=pd.read_csv(O/'GPX3_PT_radial/results/paired.csv').query('method=="primary"')
rad=pd.read_csv(O/'GPX3_PT_radial/results/curves.csv').query('state!="Random"').copy()
rad['density_per_1000_um2']=rad.extra_density*1000
q=pd.read_csv(O/'GPX3_PT_BH960/results/joint_960.csv').sort_values('rank_drop_30').set_index('gene')
raw=pd.read_csv(O/'GPX3_PT_panel/results/all30_patient_pairs.csv')
t=pd.read_csv(O/'GPX3_PT_total_check/paired.csv')
sums=pd.read_csv(O/'GPX3_PT_total_check/summary.csv').set_index(['study','gene_set'])
cov=pd.read_csv(O/'GPX3_PT_radial/results/coverage.csv')
b=p[p.metric=='extra_pct'].copy()
c=p[p.metric=='excess_pp'].sort_values(['study','delta']).copy()
assert c.groupby('study').size().tolist()==[17,13] and (c.delta<0).all() and (b.delta<0).sum()==29
assert np.allclose(c.high-c.low,c.delta) and (c.high>0).all() and (c.low>0).all()
assert len(rad)==250 and rad.groupby(['study','state']).um.nunique().eq(50).all()
assert len(q)==960 and q.all_pass.sum()==203
down=q.Calgary_sig_down&q.Edinburgh_sig_down;up=q.Calgary_sig_up&q.Edinburgh_sig_up
assert [down.sum(),up.sum(),(down&q.all_pass).sum(),(up&q.all_pass).sum()]==[94,174,92,4]
assert q.index[0]=='GPX3' and q.loc['GPX3','rank_drop_30']==1
q['category']=np.select([down,up],['Lower','Higher'],default='Other')
genes=q[down & q.all_pass & q.down_30.eq(30)].index
assert len(genes)==7 and set(genes)==set(raw.gene)
c['patient_id']=[s[0]+str(i+1).zfill(2) for s in co for i in range((c.study==s).sum())]
key=c[['study','sample','patient_id']]
raw=raw.merge(key,on=['study','sample'],validate='many_to_one')
b=b.merge(key,on=['study','sample'],validate='one_to_one')
mat=raw.pivot(index='gene',columns='patient_id',values='delta_pp').loc[genes,c.patient_id]
assert mat.shape==(7,30) and (mat<0).all().all() and np.allclose(mat.loc['GPX3'],c.delta)
assert np.allclose(mat.median(axis=1),q.loc[genes,'median_delta_30_pp'])
for study in co:assert np.isclose(q.loc['GPX3',study+'_median_delta_pp'],c[c.study==study].delta.median())
rad[['study','state','um','density_per_1000_um2']].to_csv(T/'A_radial.csv',index=False)
b.to_csv(T/'B_fraction.csv',index=False);c.to_csv(T/'C_enrichment.csv',index=False)
q.to_csv(T/'D_960_genes.csv');mat.to_csv(T/'E_7_by_30.csv')
apply_matplotlib()
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'xtick.major.size':0,'ytick.major.size':0,'axes.labelpad':6,'axes.linewidth':.65,'axes.unicode_minus':True})
fig=plt.figure(figsize=(12.9,15.4),facecolor='white')
def txt(x,y,s,size=10,col=INK,bold=False,ha='center',rot=0):
 return fig.text(x,y,s,fontsize=size,color=col,weight='bold' if bold else 'normal',va='center',ha=ha,rotation=rot)
def panel(x,y,s):txt(x,y,s,17,INK,True,'left')
def axes(rect,grid='y'):
 a=fig.add_axes(rect);a.set_axisbelow(True);a.grid(axis=grid,color=GRID,lw=.65);a.tick_params(labelsize=9.3,pad=4);return a
def keyline(x,y,name,color,typ='o',sz=6,size=9.6,style='None'):
 fig.add_artist(Line2D([x-.009,x+.009] if typ=='None' else [x],[y,y] if typ=='None' else [y],color=color,marker=typ,markersize=sz,lw=2,ls=style,transform=fig.transFigure))
 txt(x+(.014 if typ=='None' else .011),y,name,size,INK,False,'left')
# Resample patient-level paired percentage changes jointly across the four endpoints.
primary=pd.read_csv(O/'GPX3_PT_radial/results/primary.csv').query("method=='primary' and cohort=='all'").set_index(['study','metric'])
rows=[('common_960','total','960 genes · total'),('down_92','total','92 genes · total'),('GPX3','total','GPX3 · total'),('GPX3','extra','GPX3 · extracellular')]
used=[];res=[];rng=np.random.default_rng(20261220)
for study in co:
 patients=sorted(c.loc[c.study==study,'sample'])
 ix=rng.integers(len(patients),size=(20000,len(patients)))
 for k,(gs,m,lab) in enumerate(rows):
  d=t[(t.study==study)&(t.gene_set==gs)].set_index('sample').loc[patients].reset_index()
  lo=d['ref_'+m+'_per_center'].to_numpy();hi=d['inj_'+m+'_per_center'].to_numpy()
  assert (lo>0).all() and len(lo)==len(patients)
  v=100*(hi-lo)/lo
  assert np.allclose(v,d[m+'_change_pct'])
  med=np.median(v);assert np.isclose(med,sums.loc[(study,gs),m+'_median_paired_change_pct'])
  l,h=np.quantile(np.median(v[ix],axis=1),[.025,.975])
  used.append(pd.DataFrame({'study':study,'sample':patients,'endpoint':lab,'reference':lo,'injured':hi,'change_percent':v}))
  res.append(dict(study=study,endpoint=lab,n=len(v),median=med,lower=l,upper=h))
forest=pd.DataFrame(res)
forest.to_csv(T/'F_bootstrap.csv',index=False)
pd.concat(used).merge(key,on=['study','sample'],validate='many_to_one').to_csv(T/'F_paired.csv',index=False)
print(forest.round(2).to_string(index=False))
def minus(st):return st.replace('-','−')
def stat(v):return minus(f'{v:.2f}')
def sci(x):
 if x>=.001:return f'{x:.3g}'
 m,ex=f'{x:.2e}'.split('e');return m+' × 10'+str(int(ex)).translate(str.maketrans('-0123456789','⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))
def label(ax,x,y,s,sz=9.3,color=INK,bold=False,ha='center'):
 ax.text(x,y,s,transform=ax.transAxes,ha=ha,va='center',color=color,weight='bold' if bold else 'normal',fontsize=sz)
panel(.012,.981,'A');panel(.51,.981,'B')
for j,s in enumerate(co):
 x=.074+.222*j;w=.19
 a=axes([x,.827,w,.124]);txt(x+w/2,.973,s,11.3,INK,True)
 for state,col,sty in [('PT',BLUE,'-'),('Injured',GOLD,'--'),('Inflammatory',ROSE,'-.')]:
  r=rad[(rad.study==s)&(rad.state==state)]
  if len(r):a.plot(r.um,r.density_per_1000_um2,color=col,lw=1.85,ls=sty)
 a.set(xlim=(0,50),xticks=[0,10,20,30,40,50],ylim=(0,[7.3,13][j]),yticks=([0,2,4,6],[0,3,6,9,12])[j])
 x=.585+.212*j;w=.181
 g=b[b.study==s];r=primary.loc[(s,'extra_pct')]
 assert np.allclose([g.low.median(),g.high.median(),g.delta.median()],[r.median_low,r.median_high,r.median_delta])
 a=axes([x,.827,w,.115])
 txt(x+w/2,.973,s,11.3,INK,True)
 txt(x+w/2,.954,f'Median Δ = {stat(r.median_delta)} pp',10,INK,True)
 for v in g.itertuples():
  a.plot([0,1],[v.low,v.high],color=tint(BLUE,.4) if v.delta<0 else ROSE,lw=1.1 if v.delta<0 else 2.1,zorder=2 if v.delta<0 else 3)
 for pos,vals,col,marker in [(0,g.low,BLUE,'o'),(1,g.high,GOLD,'D')]:
  a.scatter(np.full(len(g),pos),vals,color=col,s=21,marker=marker,edgecolor='white',lw=.27,zorder=4)
  a.plot([pos-.122,pos+.122],[vals.median()]*2,color=INK,lw=2.05,solid_capstyle='round',zorder=5)
 a.set(xlim=(-.25,1.25),ylim=(0,51),yticks=range(0,51,10),xticks=[0,1],xticklabels=['Reference','Injured'])
 txt(x+w/2,.792,f'{(g.delta<0).sum()}/{len(g)} lower',10.1,INK,True)
 txt(x+w/2,.775,f'Holm-adjusted P = {sci(r.p_Holm)}',9.6)
txt(.021,.888,'Extracellular GPX3\nper 1,000 μm²',10.4,rot=90)
txt(.531,.884,'Extracellular GPX3\nfraction (%)',10.4,rot=90)
txt(.279,.797,'Distance from PT cell centroid (μm)',10.2)
for j,(label0,col,sty) in enumerate([('Reference PT',BLUE,'-'),('Injured PT',GOLD,'--'),('Inflammatory PT',ROSE,'-.')]):
 keyline([.077,.213,.336][j],.775,label0,col,'None',style=sty)
# GPX3 paired changes use the full frozen study-level results, not rounded patient data.
panel(.012,.741,'C')
for j,s in enumerate(co):
 g=c[c.study==s];n=len(g);xx=np.arange(n);r=primary.loc[(s,'excess_pp')]
 x=[.077,.601][j];w=[.477,.366][j]
 a=axes([x,.589,w,.13])
 txt(x+w/2,.74,f'{s}    {n}/{n} lower',11.3,INK,True)
 a.bar(xx,g.delta,width=.76,color=BLUE,lw=0,zorder=2)
 a.set(xlim=(-.56,n-.44),ylim=(-20,0),yticks=[-20,-15,-10,-5,0],xticks=xx,xticklabels=g.patient_id)
 a.spines['bottom'].set_visible(False)
 a.tick_params(axis='x',labelsize=8.5)
 a.axhline(0,color=INK,lw=1.35,clip_on=False)
 assert np.isclose(g.delta.median(),r.median_delta)
 for color,lw in [('white',2.7),(ROSE,1.5)]:a.axhline(r.median_delta,color=color,lw=lw,ls=(0,(4/lw,3/lw)),zorder=4)
 txt(x+w/2,.553,f'Median Δ = {stat(r.median_delta)} pp   (95% CI {stat(r.CI_low)} to {stat(r.CI_high)})',9.8,INK,True)
 txt(x+w/2,.536,'BH-adjusted P = '+sci(q.loc['GPX3',s+'_BH']),9.7)
txt(.022,.653,'Δ GPX3 extracellular\nenrichment (pp)',10.4,rot=90)
# The counts include GPX3. Open points failed one or more study-unit gates.
panel(.012,.501,'D');panel(.456,.501,'E')
a=axes([.069,.306,.359,.191],'both')
a.axhline(0,color='#8594A2',lw=.95);a.axvline(0,color='#8594A2',lw=.95)
for tag,col,size in [('Other','#AAB8C6',9),('Higher',GOLD,15),('Lower',BLUE,15)]:
 for passed in [False,True]:
  v=q[(q.category==tag)&(q.all_pass==passed)].drop(index='GPX3',errors='ignore')
  a.scatter(v.Calgary_median_delta_pp,v.Edinburgh_median_delta_pp,facecolors=col if passed else 'none',edgecolors='white' if passed else col,s=size,lw=.32 if passed else .63,alpha=.69 if tag=='Other' else .96)
a.set(xlim=(-9.6,6.1),ylim=(-5.85,5.4),xticks=[-8,-6,-4,-2,0,2,4],yticks=[-4,-2,0,2,4],xlabel='Calgary median Δ (pp)',ylabel='Edinburgh median Δ (pp)')
r=q.loc['GPX3'];z=(r.Calgary_median_delta_pp,r.Edinburgh_median_delta_pp)
assert (r.Calgary_median_delta_pp_rank,r.Edinburgh_median_delta_pp_rank)==(1,8)
a.scatter(*z,s=68,marker='D',color=ROSE,ec='white',lw=.5,zorder=5)
a.annotate('GPX3',xy=z,xytext=(-8.5,-1.85),fontsize=10,fontweight='bold',color=ROSE,ha='center',va='center',arrowprops=dict(arrowstyle='-',lw=.9,color=ROSE,shrinkB=5))
label(a,.04,.913,'GPX3 rank by decrease',10,ROSE,True,'left')
label(a,.04,.828,'Calgary',9.4,INK,False,'left')
label(a,.324,.828,'1 / 960',9.4,INK,True,'right')
label(a,.04,.75,'Edinburgh',9.4,INK,False,'left')
label(a,.324,.75,'8 / 960',9.4,INK,True,'right')
label(a,.805,.943,'174 higher',9.6,'#805B09',True)
label(a,.805,.88,'4 passed all filters',8.7)
label(a,.032,.055,'94 lower',9.6,BLUE,True,'left')
label(a,.218,.055,'92 passed all filters',8.8,INK,False,'left')
for x,filled,msg in [(.081,True,'Passed in all 8 units'),(.268,False,'Failed in ≥1 unit')]:
 fig.add_artist(Line2D([x],[.246],marker='o',ms=5.8,mfc=INK if filled else 'white',mec=INK,lw=0,transform=fig.transFigure))
 txt(x+.012,.246,msg,9.4,INK,False,'left')
# The 30 columns follow C exactly. Magnitudes in the adjacent bars have a linear axis.
left=.528;wd=.282;low=.317;ht=.155
norm=AsinhNorm(linear_width=.55,vmin=-20,vmax=0)
cm=LinearSegmentedColormap.from_list('decline',[BLUE,'#F6FAFD'],N=1024)
a=fig.add_axes([left,low,wd,ht]);a.axis('off')
assert mat.values.min()>=-20
a.pcolormesh(np.arange(31),np.arange(8),mat.values,cmap=cm,norm=norm,edgecolors='white',linewidth=.42,antialiased=False)
a.set(xlim=(0,30),ylim=(7,0));a.axvline(17,color='white',lw=2.5)
for j,(l,h) in enumerate([(0,17),(17,30)]): txt(left+wd*(l+h)/60,.489,co[j],10.3,INK,True)
bars=fig.add_axes([.825,low,.113,ht]);bars.axis('off')
med=q.loc[genes,'median_delta_30_pp']
bars.set(ylim=(6.5,-.5),xlim=(0,7.65))
bars.barh(np.arange(7),-med,color=[ROSE]+[BLUE]*6,height=.48)
for i,name in enumerate(genes):
 yy=low+ht*(6.5-i)/7
 txt(left-.006,yy,name,9.4,ROSE if not i else INK,not i,'right')
 bars.text(-med.iloc[i]+.18,i,stat(med.iloc[i]),va='center',ha='left',fontsize=8.9,color=ROSE if i==0 else INK,weight='bold' if i==0 else 'normal')
 txt(.968,yy,str(q.loc[name,'rank_drop_30']),9.2,ROSE if not i else INK,not i)
txt(.875,.489,'Median Δ (pp)',9.3,INK,True);txt(.968,.489,'Rank',9.1,INK,True)
for i in [0,4,8,12,16,17,20,24,29]:txt(left+wd*(i+.5)/30,.302,mat.columns[i],8,INK,False,'center',90)
cb=fig.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cm),cax=fig.add_axes([.528,.266,.285,.009]),orientation='horizontal')
cb.set_ticks([-20,-10,-5,-2,-1,-.5,0],labels=['−20','−10','−5','−2','−1','−0.5','0']);cb.outline.set_visible(False);cb.ax.minorticks_off();cb.ax.tick_params(labelsize=8.7,pad=4)
txt(.829,.271,'Δ enrichment (pp)',9.3,INK,False,'left')
panel(.012,.208,'F')
keyline(.338,.207,'Calgary (n = 17)',BLUE,'o',6.4,10.1)
keyline(.532,.207,'Edinburgh (n = 13)',ROSE,'D',5.7,10.1)
txt(.86,.207,'Median change, % (95% CI)',10.2,INK,True)
a=axes([.192,.052,.537,.133],'x')
a.axvline(0,color=INK,lw=.92,ls=(0,(4,3)))
a.set(xlim=(-90,65),xticks=range(-80,61,20),yticks=range(4),yticklabels=[v[2] for v in rows],ylim=(3.53,-.53))
a.tick_params(axis='y',labelsize=10.1,pad=10)
for j,s in enumerate(co):
 col=[BLUE,ROSE][j]
 for k,row in enumerate(forest[forest.study==s].itertuples()):
  y=k+[-.18,.18][j]
  m,l,h=row.median,row.lower,row.upper
  assert -90<l<=m<=h<65
  a.errorbar(m,y,xerr=[[m-l],[h-m]],color=col,lw=1.55,capsize=3,capthick=1.1,fmt=['o','D'][j],markersize=6.6 if j==0 else 5.9,mec='white',mew=.68,zorder=4)
  a.text(1.181,y,stat(m),color=col,weight='bold',ha='right',va='center',fontsize=9.5,transform=a.get_yaxis_transform())
  a.text(1.206,y,'('+stat(l)+' to '+stat(h)+')',color=INK,ha='left',va='center',fontsize=9.3,transform=a.get_yaxis_transform())
txt(.46,.016,'Change in detections per PT cell center (%)',10.4)
fig.canvas.draw()
for z in fig.findobj(mpl.text.Text):
 if z.get_visible() and z.get_text() and z.get_window_extent().width>0:
  box=z.get_window_extent().transformed(fig.transFigure.inverted())
  assert min(box.x0,box.y0,1-box.x1,1-box.y1)>-.001,(z.get_text(),box)
fig.savefig(out/'Figure_4.pdf');mpl.rcParams['svg.fonttype']='none';fig.savefig(out/'Figure_4.svg');fig.savefig(out/'Figure_4.png',dpi=300);fig.savefig(prev/'Figure_4_preview.png',dpi=103)
plt.close(fig)
