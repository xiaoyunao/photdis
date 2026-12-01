"""Quadrature in distance modulus and flux for a shared, fixed stellar population grid."""
import numpy as np
from numba import njit
from scipy.special import ndtr, logsumexp
from scipy.optimize import brentq
from photdis.unified_photometry import COLOUR, jacobian, magnitudes
from unified_sample_model import model_inputs
from common import *
from templates import SYSTEMS,DENS

RATE=np.log(10.)/2.5
NAMES=("G","H","G_local_density","G_wide_population","K_population_G_space","K")
# Separate bins for the posterior predictive distributions of HSC i and y relative to LS g flux.
LOGF_MIN=-12.; LOGF_STEP=.008; F_BINS=3001


def space(mu,l,b):
    d=10**((mu-10)/5)
    l,b=np.deg2rad([l,b])
    r=np.hypot(8.2-d*np.cos(b)*np.cos(l),d*np.cos(b)*np.sin(l))
    z=.025+d*np.sin(b)
    def halo(r,z):
        q=.8-.6*np.exp(1-np.sqrt(1+(r*r+z*z)/36))
        return np.sqrt(r*r+(z/q)**2+1)
    thin=np.exp(-(r-8.2)/2.6-(abs(z)-.025)/.3)
    thick=.04*np.exp(-(r-8.2)/2.-(abs(z)-.025)/.9)
    h=.005*(halo(r,z)/halo(8.2,.025))**-4.2
    return np.array([thin,thick,h]).T*d[:,None]**3


def photometry(p,scatter):
    param,local,shared=model_inputs()[0]
    native=magnitudes(p["flux"],p["mw_transmission"])
    var=(1/RATE)**2/(np.asarray(p["flux"],float)**2*p["flux_ivar"])
    cov=np.zeros((len(var),3,3)); ix=np.arange(3)
    cov[:,ix,ix]=var
    north=p["north"].astype(bool)
    J=jacobian(param[:,1])
    jac=np.zeros((north.sum(),3,6))
    jac[:,ix,2*ix]=1.; jac[:,ix,2*ix+1]=native[north]@COLOUR.T
    cov[north]=J@cov[north]@J.T+local+jac@shared@jac.transpose(0,2,1)
    cov[:,ix,ix]+=np.square(scatter)
    f=10**((22.5-np.asarray(p["common_mag0"],float))*.4)
    return f,cov*(RATE*f[:,:,None])*(RATE*f[:,None,:])


def compress(model,offset):
    a=read(ROOT/"templates/population.npz")
    mag=a["mag"].astype(float)+offset
    # Grid the common optical luminosity and the four SED colours separately.
    coords=np.column_stack((mag[:,0],mag[:,0]-mag[:,1],mag[:,1]-mag[:,2],mag[:,3]-mag[:,1],mag[:,4]-mag[:,2]))
    key=np.column_stack((np.rint(coords/[.05,.012,.012,.015,.015]),a["tags"][:,5])).astype("i4")
    cells,inv=np.unique(key,axis=0,return_inverse=True)
    weight=np.asarray(a["weights"],float)
    accum=np.stack([np.bincount(inv,x,minlength=len(cells)) for x in weight.T],axis=1)
    w=weight.sum(1); total=np.bincount(inv,w)
    m=np.stack([np.bincount(inv,w*x)/np.maximum(total,1e-300) for x in mag.T],axis=1)
    keep=total>0
    return np.ascontiguousarray(10**((22.5-m[keep])*.4)),np.ascontiguousarray(accum[keep]),cells[keep,-1].copy()


@njit(cache=True)
def integrate(f, precision, absflux, weight, grav, mu, s, sp, cluster, keep_hsc):
    n=len(mu); nt=len(weight); nm=6 if cluster>=0 else 4; step=mu[1]-mu[0]
    W=np.zeros((nm,n)); branch=np.zeros((nm,3))
    hsc=np.zeros((2,3,2,F_BINS))
    obs=precision@f
    ff=f@obs
    aa=np.empty(nt); bb=np.empty(nt); best=1.e300
    for j in range(nt):
        x,y,z=absflux[j,:3]
        a=(precision[0,0]*x*x+precision[1,1]*y*y+precision[2,2]*z*z+
           2*(precision[0,1]*x*y+precision[0,2]*x*z+precision[1,2]*y*z))
        b=x*obs[0]+y*obs[1]+z*obs[2]
        aa[j]=a; bb[j]=b
        peak=min(s[0],max(s[-1],b/a))
        best=min(best,max(0.,ff+peak*(a*peak-2*b)))
    # Relative likelihood threshold far below the dynamic range of the normalized catalogue.
    for j in range(nt):
        a,b=aa[j],bb[j]
        delta=b*b-a*(ff-best-380.)
        if delta<=0: continue
        xlo=(b-np.sqrt(delta))/a; xhi=(b+np.sqrt(delta))/a
        if xhi<s[-1] or xlo>s[0]: continue
        low=max(0,int(np.floor((-np.log(max(xhi,1e-300))/RATE-mu[0])/step)))
        high=n if xlo<=s[-1] else min(n,2+int(np.ceil((-np.log(xlo)/RATE-mu[0])/step)))
        for i in range(low,high):
            chi=max(0.,ff+s[i]*(a*s[i]-2*b))
            lik=np.exp(-.5*(chi-best))
            g=lik*(weight[j,0]*sp[i,0]+weight[j,1]*sp[i,1]+weight[j,2]*sp[i,2])
            h=lik*weight[j,2]*sp[i,2]
            local=lik*(weight[j,0]+.04*weight[j,1]+.005*weight[j,2])*s[i]**-1.5*1e-6
            wide=lik*(weight[j,3]*sp[i,0]+weight[j,4]*sp[i,1]+weight[j,5]*sp[i,2])
            for k,v in enumerate((g,h,local,wide)):
                W[k,i]+=v; branch[k,grav[j]]+=v
            if cluster>=0:
                k=lik*weight[j,6+cluster]
                kg=k*(sp[i,0]+sp[i,1]+sp[i,2])
                W[4,i]+=kg; W[5,i]+=k
                branch[4,grav[j]]+=kg; branch[5,grav[j]]+=k
            if keep_hsc:
                for band in range(2):
                    ib=min(F_BINS-1,max(0,int(np.rint((np.log(absflux[j,3+band]*s[i]/f[0])-LOGF_MIN)/LOGF_STEP))))
                    hsc[0,grav[j],band,ib]+=g; hsc[1,grav[j],band,ib]+=h
    return W,branch,hsc,best


def prior_branch(w,b,sp,mu,cluster):
    per=np.stack([w[b==j].sum(0) for j in range(3)])
    cols=[per[:,:3]@sp.sum(0),per[:,2]*sp[:,2].sum(),
          per[:,:3]@np.asarray(DENS)*np.sum(10**(.6*(mu-10))),
          per[:,3:6]@sp.sum(0)]
    if cluster>=0:
        cols.extend((per[:,6+cluster]*sp.sum(),per[:,6+cluster]*len(mu)))
    return np.asarray(cols)


def predictive(hist,gflux,observed,error,scatter):
    # Distribution in dereddened nanomaggies, including signed noise in the held-out band.
    use=hist>0
    center=gflux*np.exp(LOGF_MIN+np.flatnonzero(use)*LOGF_STEP)
    w=hist[use]/hist.sum()
    sig=np.hypot(error,scatter*RATE*center)
    mu=np.sum(w*center)
    def cdf(x): return np.sum(w*ndtr((x-center)/sig))
    def q(level): return brentq(lambda x:cdf(x)-level, np.min(center-12*sig),np.max(center+12*sig))
    ll=logsumexp(np.log(w)-np.log(sig)-.5*((observed-center)/sig)**2)-.5*np.log(2*np.pi)
    return np.r_[ll,observed-mu,cdf(observed),[q(a) for a in (.025,.16,.5,.84,.975)]]
