#!/usr/bin/env python3
"""Read actual archived Photdis PDFs. Requires only NumPy."""
import argparse
import json
from pathlib import Path
import numpy as np

PROBS = np.array([.025,.16,.5,.84,.975])
SHELLS = np.array([0,2,5,10,20,50,np.inf])


def quantiles(edges, mass):
    cumulative = np.cumsum(mass,axis=1)
    cumulative /= cumulative[:,-1,None]
    idx = np.argmax(cumulative[:,:,None]>=PROBS,axis=1)
    rows = np.arange(len(mass))[:,None]
    before = np.where(idx>0,cumulative[rows,np.maximum(idx-1,0)],0)
    after = cumulative[rows,idx]
    fraction = np.divide(PROBS-before,after-before,out=np.zeros_like(before),where=after>before)
    return edges[rows,idx]+fraction*(edges[rows,idx+1]-edges[rows,idx])


def shell_mass(edges,mass):
    with np.errstate(divide='ignore'):
        cuts = 10+5*np.log10(SHELLS)
    cdf = np.array([(mass*np.clip((cut-edges[:,:-1])/np.diff(edges,axis=1),0,1)).sum(1)
                    for cut in cuts]).T
    return np.diff(cdf,axis=1)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=Path(__file__).with_name('real_sources.npz'))
    args=parser.parse_args()
    with np.load(args.data,allow_pickle=False) as a:
        valid=a['has_pdf']
        mass=a['qrf_mu_mass'][valid]
        edges=a['qrf_mu_edges'][valid]
        assert (a['TYPE']=='PSF').all()
        np.testing.assert_allclose(mass.sum(1),1,atol=1e-7,rtol=0)
        recovered=10**((quantiles(edges,mass)-10)/5)
        error=abs(5*np.log10(recovered/a['qrf_quantiles_kpc'][valid])).max()
        bins=shell_mass(edges,mass)
        shell_error=abs(bins-a['qrf_bins'][valid]).max()
        # Legacy stores inverse-Mg quantiles and reverses the axis into mu.
        # At zero-density CDF plateaus the chosen inverse convention may differ.
        assert error < 1e-6, error
        assert shell_error < 2e-6, shell_error
        assert ((a['state'][valid]==3)&(a['GRZ_ROW_STATE'][valid]>=0)).all()
        core=a['SCIENCE_TIER']>0
        assert np.all(a['area_unmasked_deg2']>=0)
        result=dict(rows=len(valid),full_pdf=int(valid.sum()),core=int(core.sum()),
                    states={str(k):int((a['state']==k).sum()) for k in np.unique(a['state'])},
                    max_inverse_cdf_difference_mag=float(error),max_shell_probability_error=float(shell_error),
                    source_ids=[int(x) for x in a['ls_id']],
                    mean_probability_5_10=float(bins[:,2].mean()))
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
