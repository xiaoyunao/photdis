"""Compare G and H in flux space for identical HSC sources, using sky microblocks."""
import numpy as np
import pandas as pd
import healpy as hp
from common import *
from photdis_closeout_common import block_draws,interval,ess


def run():
    start();rows=[]
    proto=doc(OUT/"protocol.json")
    for role in ("ELAIS-N1","E-COSMOS"):
        path=ROOT/"rosters"/(role+".npz")
        p=read(verified_input(path,OUT,proto["rosters"][role]["sha256"]))
        pieces=[]
        for path in sorted((ROOT/"predictions").glob(role+"_*.npz")):
            stamp=doc(path.with_suffix(".json"))
            assert stamp["protocol"]==sha(OUT/"protocol.json")
            pieces.append(read(verified_input(path,OUT,stamp["sha256"]),("ls_id","mu","shells","held_predictive","misfit")))
        z={k:np.concatenate([a[k] for a in pieces]) for k in pieces[0]}
        np.testing.assert_array_equal(z["ls_id"],p["ls_id"])
        block=hp.ang2pix(128,p["RA"],p["DEC"],nest=True,lonlat=True)
        dmu=z["mu"][:,1,2]-z["mu"][:,0,2]
        dfar=(z["shells"][:,1,2:]-z["shells"][:,0,2:]).sum(1)
        sensitive=(abs(dmu)>=.5)|(abs(dfar)>=.20)
        for band,name in enumerate(("i","y")):
            s=z["held_predictive"][:,:,band]
            for lo in [20,21,22]:
                r=p["common_observed_r"]
                ok=(r>=lo)&(r<lo+1)&np.isfinite(s[:,:,0]).all(1)
                w=p["weight"][ok]
                _,inv,draw=block_draws(block[ok])
                n=np.bincount(inv,w)
                logdelta=s[ok,1,0]-s[ok,0,0]
                value=np.bincount(inv,w*logdelta)
                ci=interval((draw@value)/(draw@n))
                both=np.all((s[ok,:,2]>=.025)&(s[ok,:,2]<=.975),axis=1)&~z["misfit"][ok]
                rows.append(dict(field=role,band=name,r_low=lo,r_high=lo+1,n=ok.sum(),weighted_total=w.sum(),ess=ess(w),microblocks=len(n),
                            H_minus_G_logscore=np.average(logdelta,weights=w),low95=ci[0],high95=ci[1],
                            both_pass95_optical_fit=np.average(both,weights=w),n_both=both.sum(),sensitivity_within_both=np.average(sensitive[ok][both],weights=w[both]) if both.any() else None))
    pd.DataFrame(rows).to_csv(OUT/"heldout_paired.csv",index=False)


if __name__=="__main__":run()
