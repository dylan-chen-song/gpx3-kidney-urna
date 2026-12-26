exec(open('work/check_celllike_stages.py').read().split('cols=')[0])
import scipy.sparse as sp
for pkg,x in d.groupby('pkg'):
 x=x.sort_values('j'); G=len(x)
 base=Path('work/GPX3_allgenes_diffusion/intermediate')/pkg
 T=sp.load_npz(base/'n.npz')[:,:G].tocsr().astype(float)
 assert np.array_equal(np.asarray(T.sum(axis=0)).ravel(),x.total.values)
 ext=np.load(base/'exterior.npz')
 g=ext['g']; keep=g<G;b=ext['block'][keep];g=g[keep]
 o=np.load(base/'calls2.npz')['bio']==2
 O=sp.csr_matrix((np.ones(o.sum()),(b[o],g[o])),shape=T.shape)
 assert np.array_equal(np.asarray(O.sum(axis=0)).ravel(),x.O.values)
 L=T.tocoo();bid=L.row;gid=L.col;cnt=L.data
 den=np.asarray(T.sum(axis=1)).ravel()[bid]-cnt
 w=np.divide(cnt,den,out=np.zeros_like(cnt),where=den>0)
 own=O[bid,gid].A1
 def calc(flag):
  ref=(O@flag)[bid]-own*flag[gid]
  return 100*(x.O_matched.values*flag-np.bincount(gid,weights=ref*w,minlength=G))/x.total.values
 assert np.allclose(calc(np.ones(G)),x.other_excess)
 assert np.allclose(calc(x.kept.values.astype(float)),x.final_excess)
 d.loc[x.index,'p99_excess']=calc(x.gate.values.astype(float))
cols=['scorable_pp','other_excess','p99_excess','final_excess','before','after','p99','final']
z=d.groupby(['study','gene'])[cols].mean().reset_index()
a=pd.read_csv(root/'results/01_panel.csv').merge(z,on=['study','gene'],validate='one_to_one')
for x,y in [('other_pct','after'),('retained_pct','final'),('full_pp','final_excess')]:assert np.allclose(a[x],a[y])
a['logCPM']=np.log10(a.cpm);a['logLen']=np.log2(a.length);a['logUTR']=np.log2(1+a.utr3)
rows=[]
for st,t in a.groupby('study'):
 for v in cols:
  m=sm.ols(v+'~logCPM+signal+logLen+logUTR',t).fit(cov_type='HC3',use_t=True)
  rows.append([st,v,int(m.nobs),m.params['logCPM'],*m.conf_int().loc['logCPM'],m.pvalues['logCPM']])
r=pd.DataFrame(rows,columns=['study','stage','n','coef','lo','hi','p']);print(r.round(5).to_string(index=False));r.to_csv('work/panel_sign_check.csv',index=False)
