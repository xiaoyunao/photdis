"""Compute six unnormalized component kernels under a single flux likelihood."""
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
import sys
import time

import numpy as np
from numba import njit

from mixed_common import atomic_npz, read, require_compute, save_json, sha, take
from physics import RATE, DENS, compress, integrate, space
from posterior import CAL, POP, flux_integral, infrared_photometry
from prepare import ROOT, checked, doc

SCENARIOS=('P0','Ppop','Phalf','Pdouble')
COMPONENTS=('thin disk','thick disk','halo')
BRANCHES=('logg >= 4','logg < 3.5','3.5 <= logg < 4')


def wise_population(cal):
    p=read(POP,['mag','weights','tags'])
    mags=p['mag'][:,[0,1,2,5]].astype(float)
    mags+=np.r_[cal['offset'][:3],cal['w1_offset']]
    g,r,z,w=mags.T
    coords=np.column_stack((g,g-r,r-z,z-w))
    key=np.rint(coords/[.05,.012,.012,.015]).astype('i4')
    cells,inv=np.unique(key,axis=0,return_inverse=True)
    w=p['weights'][:,:6].astype(float)
    gravity=p['tags'][:,5].astype(int)
    idx=3*inv+gravity
    n=len(cells)
    kernels=np.stack([np.bincount(idx,x,minlength=3*n).reshape(n,3) for x in w.T],axis=1)
    original=np.stack([np.bincount(inv,x,minlength=n) for x in w[:,:3].T],axis=1)
    total=original.sum(1)
    np.testing.assert_allclose(kernels[:,:3].sum(2),original,atol=1e-15)
    # Reproduce the archived W1 cell centers with the original summation order.
    base=w[:,:3].sum(1)
    wide=w[:,3:].sum(1)
    extra=np.bincount(inv,wide,minlength=n)
    b=np.stack([np.bincount(inv,base*x,minlength=n) for x in mags.T],axis=1)
    e=np.stack([np.bincount(inv,wide*x,minlength=n) for x in mags.T],axis=1)
    keep=(total+extra)>0
    center=np.where(total[:,None]>0,b/np.maximum(total[:,None],1e-300),
                    e/np.maximum(extra[:,None],1e-300))
    return np.ascontiguousarray(10**((22.5-center[keep])*.4)),np.ascontiguousarray(kernels[keep])


def optical_population(cal):
    flux,weight,branch=compress(None,np.array(cal['offset']))
    w=np.zeros((len(flux),6,3))
    w[np.arange(len(flux)),:,branch]=weight[:,:6]
    return np.ascontiguousarray(flux[:,:3]),w,flux,weight,branch


@njit(cache=True)
def joint_integral(f,precision,absolute,weight,mu,scale,density):
    obs=precision@f
    ff=f@obs
    n=len(weight)
    a=np.empty(n)
    b=np.empty(n)
    best=1e300
    for j in range(n):
        aa=0.
        bb=0.
        for k in range(len(f)):
            x=absolute[j,k]
            aa+=precision[k,k]*x*x
            bb+=x*obs[k]
            for m in range(k):
                aa+=2*precision[k,m]*x*absolute[j,m]
        a[j],b[j]=aa,bb
        t=min(scale[0],max(scale[-1],bb/aa))
        best=min(best,max(0.,ff+t*(aa*t-2*bb)))
    result=np.zeros((6,3,len(mu)))
    step=mu[1]-mu[0]
    for j in range(n):
        aa,bb=a[j],b[j]
        delta=bb*bb-aa*(ff-best-380.)
        if delta<=0.:
            continue
        lo=(bb-np.sqrt(delta))/aa
        hi=(bb+np.sqrt(delta))/aa
        if hi<scale[-1] or lo>scale[0]:
            continue
        left=max(0,int(np.floor((-np.log(max(hi,1e-300))/RATE-mu[0])/step)))
        right=len(mu) if lo<=scale[-1] else min(len(mu),2+int(np.ceil((-np.log(lo)/RATE-mu[0])/step)))
        for i in range(left,right):
            chi=max(0.,ff+scale[i]*(aa*scale[i]-2*bb))
            like=np.exp(-.5*(chi-best))
            for k in range(6):
                v=like*density[i,k%3]
                for bidx in range(3):
                    result[k,bidx,i]+=v*weight[j,k,bidx]
    return result


def scenarios(joint):
    j=joint[:3]
    base=j.sum(axis=0)
    full=np.stack((base,joint[3:].sum(axis=0),j[0]+j[1]+.5*j[2],j[0]+j[1]+2*j[2]))
    return full/full.sum(axis=(1,2))[:,None,None]


def one(args):
    branch,i=args
    flux,precision,absflux,weight,mu,scale,l,b=STATE[branch]
    density=space(mu,l[i],b[i])
    return joint_integral(flux[i],precision[i],absflux,weight,mu,scale,density)


def main(workers):
    global STATE
    require_compute()
    design=doc(ROOT/'prior_design.json')
    p=checked(ROOT/'prior_roster.npz',design['roster'])
    assert len(p['ls_id'])==1024 and DENS[2]==.005
    cal=doc(CAL)
    libraries=(optical_population(cal),wise_population(cal))
    dest=ROOT/'prior_integrals'
    dest.mkdir(exist_ok=True)
    STATE={}
    i_by_branch=[]
    axes=[]
    for branch in (0,1):
        idx=np.flatnonzero(p['use_w1']==bool(branch))
        i_by_branch.append(idx)
        q=take(p,idx)
        flux,cov=infrared_photometry(q,cal,bool(branch))
        step=cal['step'] if branch else cal['optical_step']
        lo,hi=cal['limits']
        edges=np.linspace(lo,hi,1+round((hi-lo)/step))
        mu=(edges[1:]+edges[:-1])/2
        absolute,w=libraries[branch][:2]
        STATE[branch]=flux,np.linalg.inv(cov),absolute,w,mu,10**(-.4*mu),q['l'],q['b']
        axes.append(edges)
    np.testing.assert_array_equal(*axes)
    replay=[]
    for branch in (0,1):
        f,precision,absolute,w,mu,scale,l,b=STATE[branch]
        if branch:
            reference=read(CAL.parent/'library_w1.npz')
        else:
            saved_flux,saved_w,gravity=libraries[0][2:]
        for i in range(min(4,len(f))):
            density=space(mu,l[i],b[i])
            joint=one((branch,i))
            if branch:
                older=flux_integral(f[i],precision[i],reference['absolute'],reference['weight'],mu,scale,density)[0]
                before=older/older.sum()
            else:
                older=integrate(f[i],precision[i],saved_flux,saved_w,gravity,mu,scale,density,-1,False)[0]
                before=older[0]/older[0].sum()
                np.testing.assert_allclose(scenarios(joint)[1].sum(0),older[3]/older[3].sum(),atol=2e-9)
            diff=np.sum(abs(scenarios(joint)[0].sum(0)-before))
            assert diff<1e-7,(branch,diff)
            replay.append(float(diff))
    order={int(i):(branch,k) for branch,ix in enumerate(i_by_branch) for k,i in enumerate(ix)}
    logs=[]
    with ProcessPoolExecutor(workers,mp_context=get_context('fork')) as ex:
        for j in range(0,1024,128):
            start=time.monotonic()
            path=dest/f'{j:04}.npz'
            stamp=path.with_suffix('.json')
            keys=p['ls_id'][j:j+128]
            if stamp.exists():
                old=doc(stamp)
                assert old['sha256']==sha(path) and old['roster']==design['roster']
                logs.append(old)
                continue
            rows=list(ex.map(one,[order[i] for i in range(j,j+128)],chunksize=4))
            raw=np.asarray(rows)
            assert np.isfinite(raw).all() and (raw>=0).all()
            # Separate common scaling preserves ratios between all component integrals.
            scale=raw.sum(axis=(1,2,3))
            atomic_npz(path,ls_id=keys,use_w1=p['use_w1'][j:j+128],edges=axes[0],
                        joint=(raw/scale[:,None,None,None]).astype('f4'),common_scale=scale)
            rec=dict(n=128,ordinal=j,sha256=sha(path),roster=design['roster'],seconds=time.monotonic()-start)
            save_json(stamp,rec)
            logs.append(rec)
            print(j+128,'of 1024',rec,flush=True)
    save_json(dest/'complete.json',dict(scenarios=SCENARIOS,components=COMPONENTS,branches=BRANCHES,
              calibrations=sha(CAL),likelihood='fixed input mask and effective flux covariance',halo_baseline=DENS[2],
              grid=axes[0],library_counts=[len(x[0]) for x in libraries],p0_l1=replay,parts=logs))


if __name__=='__main__':
    main(int(sys.argv[1]))
