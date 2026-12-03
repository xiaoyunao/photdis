"""A disk and halo flux posterior with the shared optical or infrared mask."""
from concurrent.futures import ProcessPoolExecutor
import json
from multiprocessing import get_context
import sys
import time

import numpy as np
from numba import njit
from scipy.special import logsumexp

from inputs import AD, OLD, OUT, PHY, ROLES, match, w1_mask
from mixed_common import atomic_npz, digest, read, require_compute, save_json, sha, take
from photdis_advisor_models import receipt_read
from physics import RATE, DENS, photometry, space, integrate as old_integrate
from inference import model_state, quantiles

BASE_PROTO=PHY/'tables/protocol.json'
CAL=OUT/'templates/likelihood.json'
POP=OUT/'templates/population_w1.npz'


def doc(path):
    return json.loads(path.read_text())


def infrared_photometry(p,cal,with_w1=True):
    flux,cov=photometry(p,np.asarray(cal['scatter'][:3]))
    if not with_w1:
        return flux,cov
    native=p['wise_flux'][:,0].astype(float)
    transmission=p['wise_mw_transmission'][:,0].astype(float)
    infrared=native/transmission
    m=np.zeros((len(flux),4,4))
    m[:,:3,:3]=cov
    m[:,3,3]=1/(p['wise_flux_ivar'][:,0]*transmission**2)+(infrared*RATE*cal['w1_scatter'])**2
    return np.column_stack((flux,infrared)),m


def population():
    p=read(POP,['mag','weights'])
    m=p['mag'][:,[0,1,2,5]].astype(float)
    return m,p['weights'][:,:3].astype(float)


def calibration():
    """Calibrate W1 against the frozen geometry anchors using their optical likelihood."""
    prior=doc(BASE_PROTO)
    path=PHY/'optical_anchors.npz'
    assert sha(path)==prior['calibration']['anchor_sha256']
    anchors=read(path)
    p,_=receipt_read(AD,'development_fields')
    idx=match(p['ls_id'],anchors['ls_id'])
    assert (idx>=0).all()
    p=take(p,idx)
    keep=w1_mask(p)
    q=take(p,keep)
    anchor=take(anchors,keep)
    assert len(q['ls_id'])>=30
    for role in ROLES:
        assert not np.intersect1d(q['ls_id'],read(OUT/'inputs'/f'{role}.npz',['ls_id'])['ls_id']).size
    np.testing.assert_allclose(q['label_mu'],anchor['mu'])
    mag,w=population()
    mag[:,:3]+=prior['calibration']['offset'][:3]
    log_weight=np.log(np.maximum(w@DENS,np.finfo(float).tiny))
    flux,cov=infrared_photometry(q,prior['calibration'],False)
    residual=[]
    for i,mu in enumerate(anchor['mu']):
        c=cov[i]/(RATE**2*flux[i,:,None]*flux[i,None,:])+anchor['error'][i]**2
        d=q['common_mag0'][i]-mu-mag[:,:3]
        score=log_weight-.5*np.sum((d@np.linalg.inv(c))*d,axis=1)
        expected=np.exp(score-logsumexp(score))@mag[:,3]
        observed=22.5-2.5*np.log10(float(q['wise_flux'][i,0])/q['wise_mw_transmission'][i,0])-mu
        residual.append(observed-expected)
    v=np.array(residual)
    center=float(np.median(v))
    scatter=float(max(.035,1.4826*np.median(abs(v-center))))
    # Freeze the same optical scatter and the independently determined W1 offset/scatter.
    result=dict(prior['calibration'],w1_offset=center,w1_scatter=scatter,anchor_n=len(v),
                anchor_ids=digest(q['ls_id']),anchors_sha256=sha(path),base_protocol=sha(BASE_PROTO),
                population=sha(POP),optical_step=prior['mu_step'],limits=prior['mu_limits'])
    save_json(CAL,result)
    print('Independent infrared calibration',len(v),center,scatter,flush=True)
    return result,q


def prepare_library(cal):
    mags,w=population()
    mags+=np.r_[cal['offset'][:3],cal['w1_offset']]
    g,r,z,w1=mags.T
    coords=np.column_stack((g,g-r,r-z,z-w1))
    key=np.rint(coords/[.05,.012,.012,.015]).astype('i4')
    cells,inv=np.unique(key,axis=0,return_inverse=True)
    accum=np.stack([np.bincount(inv,x,minlength=len(cells)) for x in w.T],axis=1)
    combined=w.sum(1)
    total=accum.sum(1)
    weight_sum=np.maximum(total,1e-300)
    mean=np.stack([np.bincount(inv,combined*x)/weight_sum for x in mags.T],axis=1)
    ok=total>0
    np.testing.assert_allclose(accum.sum(0),w.sum(0),rtol=1e-10)
    return np.ascontiguousarray(10**((22.5-mean[ok])*.4)),np.ascontiguousarray(accum[ok])


@njit(cache=True)
def flux_integral(flux,inv,absolute,weight,mu,scale,density):
    dim=len(flux)
    obs=inv@flux
    ff=flux@obs
    n=len(weight)
    aa=np.empty(n)
    bb=np.empty(n)
    best=1e300
    for j in range(n):
        a=0.
        b=0.
        for k in range(dim):
            f=absolute[j,k]
            a+=inv[k,k]*f*f
            b+=f*obs[k]
            for m in range(k):
                a+=2*inv[k,m]*f*absolute[j,m]
        aa[j]=a
        bb[j]=b
        t=min(scale[0],max(scale[-1],b/a))
        best=min(best,max(0.,ff+t*(a*t-2*b)))
    mass=np.zeros(len(mu))
    step=mu[1]-mu[0]
    for j in range(n):
        a,b=aa[j],bb[j]
        delta=b*b-a*(ff-best-380.)
        if delta<=0:
            continue
        lo=(b-np.sqrt(delta))/a
        hi=(b+np.sqrt(delta))/a
        if hi<scale[-1] or lo>scale[0]:
            continue
        left=max(0,int(np.floor((-np.log(max(hi,1e-300))/RATE-mu[0])/step)))
        right=len(mu) if lo<=scale[-1] else min(len(mu),2+int(np.ceil((-np.log(lo)/RATE-mu[0])/step)))
        for i in range(left,right):
            chi=max(0.,ff+scale[i]*(a*scale[i]-2*b))
            prior=weight[j,0]*density[i,0]+weight[j,1]*density[i,1]+weight[j,2]*density[i,2]
            mass[i]+=prior*np.exp(-.5*(chi-best))
    return mass,best


def one(index):
    p,flux,inv,logdet,library,mu,scale=STATE
    m,chi=flux_integral(flux[index],inv[index],*library,mu,scale,space(mu,p['l'][index],p['b'][index]))
    total=m.sum()
    if not np.isfinite(total) or total<=0:
        return np.full(len(mu),np.nan),np.nan,chi
    log_normalization=np.log(total)-.5*(chi+logdet[index]+len(flux[index])*np.log(2*np.pi))
    return m/total,log_normalization,chi


def run_rows(p,cal,library,step,workers):
    global STATE
    flux,cov=infrared_photometry(p,cal)
    lo,hi=cal['limits']
    edges=np.linspace(lo,hi,int(round((hi-lo)/step))+1)
    centers=(edges[:-1]+edges[1:])/2
    sign,logdet=np.linalg.slogdet(cov)
    assert (sign==1).all()
    STATE=(p,flux,np.linalg.inv(cov),logdet,library,centers,10**(-.4*centers))
    one(0)
    with ProcessPoolExecutor(workers,mp_context=get_context('fork')) as executor:
        rows=list(executor.map(one,range(len(p['ls_id'])),chunksize=8))
    mass,lognorm,chi=map(np.stack,zip(*rows))
    good=np.isfinite(lognorm)
    np.testing.assert_allclose(mass[good].sum(1),1,atol=2e-12)
    return dict(edges=edges,mass=mass,mu=quantiles(mass[good,None,:],edges)[:,0,:],valid=good,min_chi2=chi,log_normalization=lognorm)


def pilot(workers):
    cal,p=calibration()
    library=prepare_library(cal)
    atomic_npz(OUT/'templates/library_w1.npz',absolute=library[0],weight=library[1])
    # Deterministic pilot spans the full brightness range of the W1 anchor list.
    order=np.argsort(p['common_observed_r'])
    q=take(p,order[np.linspace(0,len(order)-1,min(48,len(order)),dtype=int)])
    start=time.monotonic()
    nominal=run_rows(q,cal,library,cal['optical_step'],workers)
    finer=run_rows(q,cal,library,cal['optical_step']/2,workers)
    assert nominal['valid'].all() and finer['valid'].all()
    change=np.abs(nominal['mu']-finer['mu'])
    step=cal['optical_step']
    if np.quantile(change[:,2],.95)>.025:
        step/=2
        finest=run_rows(q,cal,library,step/2,workers)
        assert np.quantile(abs(finer['mu'][:,2]-finest['mu'][:,2]),.95)<.025
    # Dropping the infrared likelihood with the exact optical library reproduces frozen G.
    (optical,optical_weights,gravity),_=model_state(cal)
    f,c=infrared_photometry(q,cal,False)
    e=nominal['edges'];mu=(e[1:]+e[:-1])/2
    scale=10**(-.4*mu)
    optical_diff=[]
    for i in range(min(6,len(f))):
        density=space(mu,q['l'][i],q['b'][i])
        inv=np.linalg.inv(c[i])
        old=old_integrate(f[i],inv,optical,optical_weights,gravity,mu,scale,density,-1,False)[0][0]
        new,_=flux_integral(f[i],inv,np.ascontiguousarray(optical[:,:3]),optical_weights[:,:3],mu,scale,density)
        optical_diff.append(np.sum(abs(old/old.sum()-new/new.sum())))
    assert max(optical_diff)<1e-8,optical_diff
    cal.update(step=step,templates=len(library[0]),pilot_n=len(q['ls_id']),
               posterior_quantile_change_q95=np.quantile(change,.95,axis=0),
               optical_replay_max_L1=max(optical_diff),pilot_seconds=time.monotonic()-start)
    save_json(CAL,cal)
    print('Frozen physical posterior',cal,flush=True)


def physical_cache(role,p):
    if role.endswith('clusters'):
        path=OLD/'cluster/G.npz'
        assert sha(path)==doc(path.with_suffix('.json'))['sha256']
        z=read(path)
        assert z['supported'].all() and np.array_equal(z['row'],np.arange(len(p['ls_id'])))
        return z['mu_edges'][0],z['mass'],z['mu']
    protocol=doc(BASE_PROTO)
    pieces=[]
    for path in sorted((PHY/'predictions').glob(role+'_*.npz')):
        meta=doc(path.with_suffix('.json'))
        assert sha(path)==meta['sha256'] and meta['protocol']==sha(BASE_PROTO)
        pieces.append(read(path,['ls_id','edges','mass','mu']))
    i=match(np.concatenate([q['ls_id'] for q in pieces]),p['ls_id'])
    assert (i>=0).all()
    return pieces[0]['edges'],np.concatenate([q['mass'][:,0] for q in pieces])[i],np.concatenate([q['mu'][:,0] for q in pieces])[i]


def evaluate(role,workers):
    p=read(OUT/'inputs'/f'{role}.npz')
    cal=doc(CAL)
    assert 'step' in cal
    predictions=OUT/'predictions'
    predictions.mkdir(exist_ok=True)
    blocks=predictions/role
    blocks.mkdir(exist_ok=True)
    lib=read(OUT/'templates/library_w1.npz')
    library=(lib['absolute'],lib['weight'])
    ix=np.flatnonzero(p['use_w1'])
    baseline=sha(CAL)
    pieces=[]
    for j in range(0,len(ix),512):
        rows=ix[j:j+512]
        path=blocks/f'B_{j:06}.npz'
        receipt=path.with_suffix('.json')
        if receipt.exists():
            rec=doc(receipt)
            assert rec['sha256']==sha(path) and rec['calibration']==baseline and rec['ids']==digest(p['ls_id'][rows])
        else:
            z=run_rows(take(p,rows),cal,library,cal['step'],workers)
            atomic_npz(path,**z)
            save_json(receipt,dict(calibration=baseline,sha256=sha(path),ids=digest(p['ls_id'][rows])))
        pieces.append((rows,read(path)))
        print(role,'infrared posterior',j+len(rows),'/',len(ix),flush=True)
    from empirical import assemble
    edges,mass,mu=physical_cache(role,p)
    keep=~p['use_w1']
    cached=np.flatnonzero(keep)
    results=[(cached,dict(mass=mass[cached],mu=mu[cached],mu_edges=np.broadcast_to(edges,(len(cached),len(edges)))))]
    for rows,z in pieces:
        ok=z['valid'];m=z['mass'][ok];e=z['edges']
        results.append((rows[ok],dict(mass=m,mu=z['mu'],mu_edges=np.broadcast_to(e,(len(m),len(e))))))
    result=assemble(p,results)
    path=predictions/f'{role}_B.npz'
    atomic_npz(path,ls_id=p['ls_id'],use_w1=p['use_w1'],**result)
    save_json(path.with_suffix('.json'),dict(sha256=sha(path),calibration=baseline,n=len(p['ls_id']),
              supported=int(result['supported'].sum()),w1_supported=int((p['use_w1']&result['supported']).sum()),
              optical_cache=len(cached)))


if __name__=='__main__':
    require_compute()
    if sys.argv[1]=='pilot':
        pilot(int(sys.argv[2]))
    else:
        evaluate(sys.argv[1],int(sys.argv[2]))
