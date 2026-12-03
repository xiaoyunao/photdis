"""Read one real sweep per survey via CFITSIO and independently replay its cuts."""
import json
import os
from pathlib import Path

import fitsio
import healpy as hp
import numpy as np
from astropy.coordinates import SkyCoord
from matplotlib.path import Path as Polygon

from match import CHANNEL, MU, edges, node_hits, polygon, validate
from scan import HERE, NSIDE, OUT, require_compute, tile_bounds, write_json


def check(marker):
    receipt = json.loads(marker.read_text())
    source = receipt["source"]
    side = source["side"]
    path = Path(source["path"])
    r0,d0,r1,d1 = tile_bounds(path)
    arrays = []
    with fitsio.FITS(str(path)) as f:
        for lo in range(0,f[1].get_nrows(),50000):
            t = f[1][lo:min(lo+50000,f[1].get_nrows())]
            ra,dec = t["RA"],t["DEC"]
            good = (np.char.strip(t["TYPE"].astype("U"))=="PSF") & (t["RELEASE"] == (11011 if side=="north" else 11010))
            good &= ((ra-r0)%360 < ((r1-r0)%360 or 360)) & (dec>=d0) & ((dec<d1) | ((d1==90) & (dec==90)))
            b = SkyCoord(ra,dec,unit="deg").galactic.b.deg
            good &= ((dec>=32.375) & (b>0)) == (side=="north")
            mag = []
            for band in "GR":
                flux, iv, tr = [t[q+"_"+band].astype("f8") for q in ("FLUX","FLUX_IVAR","MW_TRANSMISSION")]
                with np.errstate(invalid="ignore", divide="ignore"):
                    good &= np.isfinite(flux+iv+tr) & (tr>0) & (flux*np.sqrt(iv)>=5)
                    mag.append(22.5-2.5*np.log10(flux/tr))
                good &= (t["NOBS_"+band]>0) & (t["ANYMASK_"+band]==0) & (t["FRACFLUX_"+band]<.05)
            good &= mag[0]<=23.5
            arrays.append(np.stack((mag[0][good],mag[0][good]-mag[1][good],hp.ang2pix(NSIDE,ra[good],dec[good],lonlat=True)),axis=1))
    truth = np.concatenate(arrays)
    with np.load(marker.with_suffix(".npz")) as cached:
        np.testing.assert_array_equal(truth[:,2],cached["pixel"])
        np.testing.assert_array_equal(truth[:,0].astype("f4"),cached["g"])
        np.testing.assert_array_equal(truth[:,1].astype("f4"),cached["gr"])
        assert np.all(np.char.strip(cached["TYPE"])==b"PSF")
        g, c = cached["g"][:5000],cached["gr"][:5000]
    vals,nodes = node_hits(g,c,*edges(side),MU,CHANNEL)
    ref = np.stack([Polygon(polygon(side,mu)).contains_points(np.c_[c,g])
                    & (g.astype("f8")>mu+3.4) & (g<23.5) & (c>0) & (c<1) for mu in MU],axis=1)
    np.testing.assert_array_equal(nodes,ref.sum(axis=0))
    for j in range(3):
        np.testing.assert_array_equal(vals[:,j],ref[:,CHANNEL==j].sum(axis=1))
    return dict(sweep=path.name, raw=receipt["flow"]["raw"], independently_replayed=len(truth), tested_all_nodes=len(g))


if __name__ == "__main__":
    require_compute()
    validate()
    result = {}
    for side in ("north","south"):
        candidates = []
        for marker in (OUT/"selected").glob(side+"_*.json"):
            flow = json.loads(marker.read_text())["flow"]
            if flow.get("admitted",0) >= 5000:
                candidates.append((flow["raw"], marker))
        result[side] = check(min(candidates)[1])
    write_json(HERE/"checks.json", dict(replay=result, job=os.environ["SLURM_JOB_ID"]))
    print(result)
