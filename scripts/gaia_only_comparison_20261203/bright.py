"""Decompose the exact frozen M30 quadrature into MIST phase, gravity, Mg and mu."""
import gzip
import csv
import json
from pathlib import Path
import numpy as np
from numba import njit
from physics import photometry,space,SYSTEMS,RATE
from project_tiles import PHY,OUT,require_compute,atomic_npz,save_json,sha
from photdis_closeout_common import read
from v2_0_common import csv_rows


def library(offset):
    a=read(PHY/'templates/population.npz')
    mag=a['mag'].astype(float)+offset
    tags=a['tags']
    coords=np.column_stack((mag[:,0],mag[:,0]-mag[:,1],mag[:,1]-mag[:,2],mag[:,3]-mag[:,1],mag[:,4]-mag[:,2]))
    key=np.column_stack((np.rint(coords/[.05,.012,.012,.015,.015]),tags[:,5])).astype('i4')
    _,inv=np.unique(key,axis=0,return_inverse=True)
    weights=a['weights'].astype(float); total=weights.sum(1)
    sums=np.bincount(inv,total)
    m=np.column_stack([np.bincount(inv,total*x)/np.maximum(sums,1e-300) for x in mag[:,:3].T])
    # Keep the very same cell SEDs as the evaluated model, then disaggregate its population weights.
    labs,grp=np.unique(np.column_stack((tags[:,4],tags[:,5],mag[:,0]>=10)).astype('i2'),axis=0,return_inverse=True)
    pair,ix=np.unique(inv*len(labs)+grp,return_inverse=True)
    w=np.column_stack([np.bincount(ix,weights[:,j]) for j in (0,1,2,6+SYSTEMS.index('M30'))])
    use=w.sum(1)>0; cells=pair[use]//len(labs)
    return 10**(.4*(22.5-m[cells])),w[use],pair[use]%len(labs),labs,m[cells,0]


@njit(cache=True)
def integrate(ff,iv,f,w,group,mb,ng,nm,mu,s,sp,best):
    W=np.zeros((3,ng,nm,len(s)))
    y=iv@ff; norm=ff@y; step=mu[1]-mu[0]
    for j in range(len(f)):
        x=f[j]; a=x@(iv@x); b=x@y
        det=b*b-a*(norm-best-380)
        if det<=0:continue
        lo=(b-np.sqrt(det))/a; hi=(b+np.sqrt(det))/a
        if hi<s[-1] or lo>s[0]:continue
        low=max(0,int(np.floor((-np.log(max(hi,1e-300))/RATE-mu[0])/step)))
        high=len(s) if lo<=s[-1] else min(len(s),2+int(np.ceil((-np.log(lo)/RATE-mu[0])/step)))
        for i in range(low,high):
            prob=np.exp(-.5*(max(0.,norm+s[i]*(a*s[i]-2*b))-best))
            W[0,group[j],mb[j],i]+=prob*(w[j,0]*sp[i,0]+w[j,1]*sp[i,1]+w[j,2]*sp[i,2])
            W[1,group[j],mb[j],i]+=prob*w[j,3]*sp[i].sum()
            W[2,group[j],mb[j],i]+=prob*w[j,3]
    return W


def run():
    require_compute()
    protocol=json.loads((PHY/'tables/protocol.json').read_text()); cal=protocol['calibration']
    p=read(PHY/'rosters/fixed_review_clusters.npz')
    assert (p['TYPE']==b'PSF').all()
    with gzip.open('cluster_plot.csv.gz','rt') as fp:
        ids={int(r['ls_id']) for r in csv.DictReader(fp) if r['system']=='M30' and r['model']=='G' and float(r['r'])<16}
    i=np.flatnonzero(np.isin(p['ls_id'],list(ids)))
    assert len(i)==len(ids)==73
    col=-np.diff(p['common_mag0'],axis=1)
    candidates=np.flatnonzero((p['system']=='M30')&(p['common_observed_r']>=16)&(p['common_observed_r']<20))
    # Unique nearest-colour controls, with a two-colour Euclidean caliper and an absolute cap.
    delta=np.linalg.norm(col[candidates,None]-col[i],axis=2)
    nearest=delta.min(1)
    order=np.argsort(nearest,kind='stable')
    controls=candidates[order[nearest[order]<=.05][:27]]
    rows=np.r_[i,controls]; flux,cov=photometry({k:x[rows] for k,x in p.items()},cal['scatter'][:3])
    f,w,group,labs,mag=library(np.array(cal['offset'])); grid=np.arange(np.floor(mag.min()),np.ceil(mag.max())+.5,.5)
    mb=np.clip(np.searchsorted(grid,mag,side='right')-1,0,len(grid)-2)
    dest=OUT/'bright';dest.mkdir(exist_ok=True)
    result=[]; maxdiff=0.; prev=-1
    for j,k in enumerate(rows):
        chunk=int(k)//384
        if chunk!=prev:
            path=PHY/'predictions'/f'fixed_review_clusters_{chunk*384:06d}.npz'
            z=read(path,('ls_id','edges','mass','min_chi2')); prev=chunk
        idx=k%384; assert z['ls_id'][idx]==p['ls_id'][k]
        edges=z['edges']; mu=(edges[:-1]+edges[1:])/2;s=10**(-.4*mu)
        sp=space(mu,p['l'][k],p['b'][k]); best=z['min_chi2'][idx]
        q=integrate(flux[j],np.linalg.inv(cov[j]),f,w,group,mb,len(labs),len(grid)-1,mu,s,sp,best)
        norm=q.sum(axis=(1,2,3)); assert (norm>0).all()
        q/=norm[:,None,None,None]
        diff=np.max(abs(q.sum(axis=(1,2))-z['mass'][idx,[0,4,5]]))
        assert diff<1e-6,diff
        maxdiff=max(maxdiff,diff)
        hit=np.nonzero(q>0)
        atomic_npz(dest/f"{p['ls_id'][k]}.npz",index=np.array(hit,dtype='i2'),joint_mass=q[hit],
                   labels=labs,mu_edges=edges,Mg_edges=grid,model=np.array(['G','K_population_G_space','K']))
        for a,name in enumerate(('G','K_population_G_space','K')):
            weights=q[a].sum(axis=(1,2))
            for g,v in enumerate(weights):
                if v<=0:continue
                result.append(dict(ls_id=p['ls_id'][k],sample='bright' if j<len(i) else 'matched_colour',model=name,
                      r=p['common_observed_r'][k],phase=int(labs[g,0]),gravity=int(labs[g,1]),Mg_ge10=int(labs[g,2]),
                      mass=v,log_weighted_integral=np.log(v)+np.log(norm[a])-.5*(best+np.linalg.slogdet(cov[j])[1]+3*np.log(2*np.pi))))
    csv_rows(OUT/'physical_bright_branch_diagnostics.csv',result)
    save_json(dest/'complete.json',dict(n_bright=len(i),n_control=len(controls),max_marginal_error=maxdiff,
      control_caliper=.05,template=protocol['templates']['template_sha256'],archived_members=sha(Path('cluster_plot.csv.gz'))))


def branch_evidence():
    """Normalize the existing phase integrals by the actual population and distance measures."""
    import pandas as pd
    require_compute()
    meta=json.loads((PHY/'tables/protocol.json').read_text())
    _,w,group,labs,_=library(np.asarray(meta['calibration']['offset']))
    per=np.stack([np.bincount(group,weights=v,minlength=len(labs)) for v in w.T],axis=1)
    p=read(PHY/'rosters/fixed_review_clusters.npz',('ls_id','l','b'))
    ix={v:j for j,v in enumerate(p['ls_id'])}
    frame=pd.read_csv(OUT/'physical_bright_branch_diagnostics.csv')
    lo,hi=meta['mu_limits'];step=meta['mu_step'];mu=lo+(np.arange(round((hi-lo)/step))+.5)*step
    rows=[]
    for identity,data in frame.groupby('ls_id',sort=False):
        j=ix[identity]; sp=space(mu,p['l'][j],p['b'][j]).sum(0)
        priors=np.array([per[:,:3]@sp,per[:,3]*sp.sum(),per[:,3]*len(mu)])
        for k,name in enumerate(('G','K_population_G_space','K')):
            sub=data[data.model==name].set_index(['phase','gravity','Mg_ge10'])
            for g,(phase,grav,faint) in enumerate(labs):
                key=(phase,grav,faint)
                weight=priors[k,g]
                if weight<=0:continue
                if key in sub.index:
                    item=sub.loc[key].to_dict()
                else:
                    item=dict(ls_id=identity,sample=data.iloc[0]['sample'],model=name,r=data.iloc[0]['r'],
                              mass=0.,log_weighted_integral=-np.inf)
                value=item['log_weighted_integral']
                rows.append(dict(**item,phase=phase,gravity=grav,Mg_ge10=faint,prior_mass=weight/priors[k].sum(),
                               log_evidence_contribution=value-np.log(priors[k].sum()),log_likelihood_given_branch=value-np.log(weight)))
    cat=pd.DataFrame(rows)
    np.testing.assert_allclose(cat.groupby(['ls_id','model']).mass.sum(),1.,atol=1.e-10)
    np.testing.assert_allclose(cat.groupby(['ls_id','model']).prior_mass.sum(),1.,atol=1.e-10)
    cat.to_csv(OUT/'physical_bright_branch_evidence.csv.gz',index=False)


if __name__=='__main__':
    import sys
    if '--evidence' in sys.argv:branch_evidence()
    else:run()
