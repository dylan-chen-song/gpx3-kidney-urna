from base import *
def baseline(p):
 u=pkgunit[p];r=units.loc[u];G=ng[p];names=genes(p);d=root/p
 pos=[];rg=[];control=[];gtot=np.zeros(len(names),np.int64);gout=gtot.copy()
 for f in fieldlist(p):
  a=get(p,f);x,y=grid(p,a,64)
  b,ix=np.unique(x.astype('i8')*100000+y,return_inverse=True)
  gp=a.g==0;other=(a.g>0)&(a.g<G);ext=a.e>0
  n,m,yy,z=[np.bincount(ix[v],minlength=len(b)) for v in (gp,other,gp&ext,other&ext)]
  ok=(n>0)&(m>0);ee=n[ok]@ (z[ok]/m[ok])
  gtot+=np.bincount(a.g,minlength=len(names));gout+=np.bincount(a.g[ext],minlength=len(names))
  pos.append(dict(pkg=p,unit=u,fov=f,group=group(p,f),gp=gp.sum(),ext=yy.sum(),other=m.sum(),other_out=z.sum(),valid=n[ok].sum(),observed=yy[ok].sum(),expected=ee,blocks=ok.sum(),oob=(a.e==2).sum()))
 t=pd.DataFrame(pos);t.to_csv('qc/'+p+'_base.csv',index=False)
 z=t[['gp','ext','other','other_out','valid','observed','expected','blocks','oob']].sum()
 ref1=ref('R1_GPX3_local64').set_index('unit').loc[u]
 z['local_pp']=100*(z.observed-z.expected)/z.valid
 for col in ['valid','observed','expected','local_pp']:
  z['ref_'+col]=float(ref1[col]);z['error_'+col]=z[col]-float(ref1[col])
 z['pass_R1']=abs(z.error_expected)<1e-6 and abs(z.error_local_pp)<1e-8 and z.error_observed==0 and z.error_valid==0
 R=ref('negative_probes');ctrl=R[R.unit==u].set_index('target').loc[names[G:]].copy();ctrl['recounted']=gout[G:];ctrl['total']=gtot[G:];ctrl['delta']=ctrl.recounted-ctrl.outside;ctrl.to_csv('qc/'+p+'_controlcheck.csv')
 hp=p[0]=='H';rawq=np.load(d/'rawqc.npz') if hp else None
 m=dict(study=r.study,pkg=p,unit=u,run=r.run,original_gp=int(rawq['rawgp'] if hp else z.gp*r.multiplicity),quality_loss=int(rawq['rawgp']-z.gp) if hp else 0,multiplicity=r.multiplicity,GPX3=int(z.gp),N=int(z.ext),other=int(z.other),other_ext=int(z.other_out),fovs=len(pos) if not hp else None,probes=len(ctrl),probe_errors=int((ctrl.delta!=0).sum()),oob=int(z.oob),unassigned_inside_polygon=int(np.load(d/'inside.npz')['n']) if hp else None,gp_unassigned_inside_polygon=int(np.load(d/'inside.npz')['gp']) if hp else None,matched=all(z[k]*r.multiplicity==r[j] for k,j in zip(['gp','ext','other','other_out'],['GPX3_n','GPX3_out','other_n','other_out'])))
 log(p,z.pass_R1,z.error_expected,m['matched'],m['probe_errors'])
 return dict(pkg=p,unit=u,**z.to_dict()),m
if __name__=='__main__':
 from concurrent.futures import ProcessPoolExecutor
 with ProcessPoolExecutor(3) as ex:xx=list(ex.map(baseline,pkgs))
 a,b=map(pd.DataFrame,zip(*xx));a.to_csv('qc/R1_reproduction.csv',index=False);b.to_csv('qc/input_counts.csv',index=False)
 reg=pd.concat([pd.read_csv('qc/'+p+'_registration.csv') for p in pkgs[:9]])
 rg=pd.concat([reg,b[b.pkg.str.startswith('H')]],ignore_index=True)
 rg.to_csv('qc/registration.csv',index=False)
 orig=ref('Calgary_donors').set_index('donor')
 donor=reg[reg.pkg.str.startswith('C')].groupby('sample')[['GPX3_n','GPX3_out']].sum();assert (orig.loc[donor.index,donor.columns]==donor).all().all()
 t=pd.concat([pd.read_csv('qc/'+p+'_base.csv') for p in pkgs[:4]])
 t.groupby(['pkg','group']).sum(numeric_only=True).to_csv('qc/R1_Calgary_groups.csv')
 assert a.pass_R1.all() and b.matched.all() and (b.probe_errors==0).all()
