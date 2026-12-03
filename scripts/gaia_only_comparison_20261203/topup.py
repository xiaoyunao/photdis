"""Compute only fixed G for predeclared, newly sampled geometric review objects."""
import json
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from numba import njit
from project_tiles import OUT,PHY,require_compute,atomic_npz,save_json,sha
from photdis_closeout_common import read
from physics import compress,space,photometry,RATE
from inference import quantiles


@njit(cache=True)
def integrate_g(f,iv,templates,weights,mu,scale,sp):
    n=len(templates)
    y=iv@f; c=f@y; best=1.e300
    a=np.empty(n);b=np.empty(n)
    for j in range(n):
        x=templates[j]
        a[j]=x@(iv@x); b[j]=x@y
        t=min(scale[0],max(scale[-1],b[j]/a[j]))
        best=min(best,max(0.,c+t*(t*a[j]-2*b[j])))
    result=np.zeros(len(mu));step=mu[1]-mu[0]
    for j in range(n):
        det=b[j]**2-a[j]*(c-best-380.)
        if det<=0:continue
        low=(b[j]-np.sqrt(det))/a[j];high=(b[j]+np.sqrt(det))/a[j]
        if high<scale[-1] or low>scale[0]:continue
        first=max(0,int(np.floor((-np.log(max(high,1e-300))/RATE-mu[0])/step)))
        last=len(mu) if low<=scale[-1] else min(len(mu),int(np.ceil((-np.log(low)/RATE-mu[0])/step))+2)
        for i in range(first,last):
            chi=max(0.,c+scale[i]*(a[j]*scale[i]-2*b[j]))
            result[i]+=np.exp(-.5*(chi-best))*(weights[j,0]*sp[i,0]+weights[j,1]*sp[i,1]+weights[j,2]*sp[i,2])
    return result/result.sum()


def one(i):
    f,iv,t,w,mu,s,p=STATE
    return integrate_g(f[i],iv[i],t,w,mu,s,space(mu,p['l'][i],p['b'][i]))


def run(workers):
    global STATE
    require_compute()
    if 'gaia_topup' not in json.loads((OUT/'freeze.json').read_text())['roles']:
        print('Original fixed role has sufficient 10–20 sigma references');return
    prot=json.loads((PHY/'tables/protocol.json').read_text());cal=prot['calibration']
    t,w,_=compress(None,np.array(cal['offset']))
    step=prot['mu_step']; lo,hi=prot['mu_limits'];edges=np.linspace(lo,hi,round((hi-lo)/step)+1);mu=(edges[1:]+edges[:-1])/2
    t=np.ascontiguousarray(t[:,:3]);w=np.ascontiguousarray(w[:,:3]);s=10**(-.4*mu)
    # Reproduce a cached development prediction before forecasting any added IDs.
    p=read(PHY/'rosters/development_fields.npz')
    f,c=photometry({k:v[:1] for k,v in p.items()},cal['scatter'][:3])
    test=integrate_g(f[0],np.linalg.inv(c[0]),t,w,mu,s,space(mu,p['l'][0],p['b'][0]))
    with np.load(PHY/'predictions/development_fields_000000.npz') as old:
        np.testing.assert_allclose(test,old['mass'][0,0],rtol=1e-7,atol=1e-10)
    path=OUT/'rosters/gaia_topup.npz';p=read(path)
    f,c=photometry(p,cal['scatter'][:3]);STATE=f,np.linalg.inv(c),t,w,mu,s,p
    with ProcessPoolExecutor(workers,mp_context=get_context('fork')) as ex:
        m=np.stack(list(ex.map(one,range(len(f)),chunksize=32)))
    dest=OUT/'predictions/gaia_topup/G.npz';dest.parent.mkdir(parents=True,exist_ok=True)
    atomic_npz(dest,ls_id=p['ls_id'],TYPE=p['TYPE'],row=np.arange(len(f)),supported=np.ones(len(f),bool),
               mu=quantiles(m,edges),mu_edges=np.broadcast_to(edges,(len(m),len(edges))),mass=m)
    save_json(dest.with_suffix('.json'),dict(sha256=sha(dest),frozen_roster=sha(path),n=len(m),model='G'))


if __name__=='__main__':
    import sys
    run(int(sys.argv[1]))
