"""Extract nonrotating DECam/HSC nodes and integrate a coeval system population."""
import argparse
from io import BytesIO
import re
import tarfile
import numpy as np
from scipy.special import ndtr
from common import *

AGES=np.array([6.,7.,8.,8.7,9.,9.4,9.7,9.85,9.95,10.,10.05,10.10])
SYSTEMS=("M5","M13","M30","M92","NGC_6362")
CLUSTER_FE=(-1.29,-1.53,-2.27,-2.31,-.99)
COMP=("thin","thick","halo")
FE=(-.2,-.7,-1.6)
SIGFE=(.3,.4,.5)
ALPHA=(0.,.2,.4)
DENS=(1.,.04,.005)
P_NAMES=(*COMP,"wide_thin","wide_thick","wide_halo",*SYSTEMS)


def extract(band):
    raw=ROOT/"templates"/(band+".txz")
    dest=raw.parent/band
    dest.mkdir(exist_ok=True)
    files=[]
    with tarfile.open(raw,"r|xz") as arc:
        for member in arc:
            if not member.isfile() or "vvcrit0.0_full.iso." not in member.name:
                continue
            stream=arc.extractfile(member)
            header=[stream.readline() for _ in range(10)]
            assert b"2.5" in header[0] and b"(AB)" in header[2]
            _,_,fe,alpha,rotation=map(float,header[5][1:].split())
            assert rotation==0
            # Keep the metal-poor tail and a 0.25/0.5-dex abundance mesh.
            blocks=[]
            for line in stream:
                if not line.startswith(b"# number of EEPs"):
                    continue
                n=int(line.split(b'=')[1].split()[0])
                stream.readline()
                labels=stream.readline().decode().lstrip("# ").split()
                cols=["EEP","log10_isochrone_age_yr","initial_mass","star_mass","log_g","phase"]
                cols+=["DECam_g","DECam_r","DECam_z"] if band=="DECam" else ["hsc_i","hsc_y"]
                first=stream.readline()
                age=float(first.split()[1])
                lines=[stream.readline() for _ in range(n-1)]
                if np.min(abs(AGES-age))<1.e-5:
                    blocks.append(np.loadtxt(BytesIO(first+b"".join(lines)),usecols=[labels.index(x) for x in cols],ndmin=2))
            key=f"fe{fe:+.2f}_a{alpha:+.2f}.npz"
            if (dest/key).is_file() and key in files:
                raise ValueError(key)
            atomic_npz(dest/key,table=np.vstack(blocks),fe=fe,alpha=alpha)
            files.append(key)
    save_json(OUT/f"nodes_{band}.json",dict(url=f"https://mist.science/data/tarballs_v2.5/isos/{band}.txz",
              sha256=sha(raw),version="2.5",photometry="AB 10 pc",rotation=0,log_age=AGES,files=sorted(files)))


def widths(centers,low,high):
    return np.clip(np.r_[low,(centers[:-1]+centers[1:])/2,high],low,high)


def gaussian(edges,mean,sigma):
    p=np.diff(ndtr((edges-mean)/sigma))
    return p/p.sum()


def build(w1_nodes=None, destination=None):
    base=ROOT/"templates"
    optical=doc(OUT/"nodes_DECam.json"); deep=doc(OUT/"nodes_HSC.json")
    assert optical["files"]==deep["files"]
    tables=[]
    for file in optical["files"]:
        a=read(base/"DECam"/file); b=read(base/"HSC"/file)
        np.testing.assert_array_equal(a["table"][:,:6],b["table"][:,:6])
        photometry=[a["table"],b["table"][:,6:]]
        if w1_nodes is not None:
            w=read(w1_nodes/file)["table"]
            np.testing.assert_array_equal(a["table"][:,:6],w[:,:6])
            photometry.append(w[:,6:])
        tables.append((float(a["fe"]),float(a["alpha"]),np.column_stack(photometry)))
    metals=np.unique([x[0] for x in tables]); alphas=np.unique([x[1] for x in tables])
    ages=10**(AGES-9)
    te=widths(ages,ages[0],13.8); ze=widths(metals,min(metals),max(metals)); ae=widths(alphas,min(alphas),max(alphas))
    mags=[]; meta=[]; weights=[]
    for fe,alpha,t in tables:
        zi=np.searchsorted(metals,fe); ai=np.searchsorted(alphas,alpha)
        for ti,logage in enumerate(AGES):
            iso=t[np.isclose(t[:,1],logage,atol=1.e-6,rtol=0)]
            iso=iso[(iso[:,2]>=.08)&np.isfinite(iso).all(1)&(np.abs(iso[:,6:])<50).all(1)]
            if len(iso)<2: continue
            iso=iso[np.argsort(iso[:,2],kind="stable")]
            mass=iso[:,2]
            edges=widths(mass,mass.min(),mass.max())
            dm=np.diff(edges)
            imf=dm*np.where(mass<.5,mass**-1.3,.5*mass**-2.3)
            prior=[]
            for ci,name in enumerate(P_NAMES):
                k=ci%3
                if ci<3:
                    age_mean=13.8/(1+np.exp((FE[k]+.5)/.5))
                    temporal=gaussian(te,age_mean,np.clip((13.8-age_mean)/2,1,4))[ti]
                    metal=gaussian(ze,FE[k],SIGFE[k])[zi]
                elif ci<6:
                    temporal=np.diff(te)[ti]/np.ptp(te); metal=np.diff(ze)[zi]/np.ptp(ze)
                else:
                    temporal=np.diff(np.clip(te,10,13.8))[ti]/3.8
                    metal=gaussian(ze,CLUSTER_FE[ci-6],.15)[zi]
                alpha_p=gaussian(ae,ALPHA[k] if ci<6 else .4,.1)[ai]
                prior.append(temporal*metal*alpha_p)
            # Compress adjacent EEPs only within a photometrically and physically resolved cell.
            # Each representative carries the sum of the IMF integral over those mass intervals.
            ph=iso[:,5].astype(int)
            gravity=np.where(iso[:,4]>=4,0,np.where(iso[:,4]<3.5,1,2))
            raw=iso[:,6:]
            stellar=10**(-.4*raw)
            for q,frac in ((None,.7),(.125,.075),(.375,.075),(.625,.075),(.875,.075)):
                combined=raw
                if q is not None:
                    second=mass.min()+q*(mass-mass.min())
                    companion=np.column_stack([np.interp(second,mass,col) for col in stellar.T])
                    combined=-2.5*np.log10(stellar+companion)
                colour=combined-combined[:,:1]
                key=np.column_stack((np.floor(combined[:,0]/.08),np.floor(colour[:,1:]/.018),ph,gravity))
                begin=np.r_[0,np.where(np.any(np.diff(key,axis=0),axis=1))[0]+1]
                weight=np.add.reduceat(imf,begin)*frac
                ok=weight>0
                mean=np.add.reduceat(combined*imf[:,None],begin,axis=0)[ok]*frac/weight[ok,None]
                ix=begin[ok]
                mags.append(mean.astype("f4")); weights.append(weight[ok,None]*prior)
                meta.append(np.column_stack((np.full(len(ix),fe),np.full(len(ix),alpha),np.full(len(ix),ages[ti]),mass[ix],
                                             ph[ix],gravity[ix],np.full(len(ix),q is not None))))
    mag=np.concatenate(mags); tags=np.concatenate(meta).astype("f4"); w=np.concatenate(weights)
    w/=w.sum(0)
    assert np.isfinite(w).all()
    path=base/"population.npz" if destination is None else destination
    atomic_npz(path,mag=mag,tags=tags,weights=w.astype("f4"),names=np.array(P_NAMES),metals=metals,alphas=alphas,ages=ages)
    receipt=OUT/"template_population.json" if destination is None else path.with_suffix(".json")
    save_json(receipt,dict(n=len(mag),models=P_NAMES,metadata=["initial_FeH","alpha","age_Gyr","primary_initial_mass","phase","gravity","binary"],
              metals=metals,alphas=alphas,ages=ages,phase_codes=np.unique(tags[:,4]),mass_range=[tags[:,3].min(),tags[:,3].max()],
              binary_mass=(w*tags[:,6,None]).sum(0),template_sha256=sha(path),
              archives={x:doc(OUT/f"nodes_{x}.json")["sha256"] for x in ("HSC","DECam")}))


if __name__=="__main__":
    parser=argparse.ArgumentParser();parser.add_argument("stage");args=parser.parse_args()
    start()
    if args.stage=="build": build()
    else: extract(args.stage)
