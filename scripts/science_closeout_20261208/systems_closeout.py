"""Replay the previously published GD-1 and imaging seam rosters with the final model."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from final_a import context, predict, sample_index
from inputs import FROZEN, native, w1_mask, match, enrich
from mixed_common import ROOT as MIX, atomic_npz, read, require_compute, sha, take
from photdis_closeout_seam import pair_inputs
from photdis.stage1 import tile_bounds
from photdis_closeout_systems import WIDTHS
from prepare import ROOT, R_EDGES, doc
from unified_sample_production import histogram_cdf


def gd1(models,workers):
    p=read(MIX/'rosters/GD-1.npz')
    assert len(p['ls_id'])==262 and (p['TYPE']==b'PSF').all()
    p['native_row']=np.empty(262,dtype=int)
    p['MASKBITS']=np.empty(262,dtype='i4')
    for part in np.unique(p['partition']):
        take_part=p['partition']==part
        t=read(FROZEN/'sample/partitions'/part/'sources.npz',['row','ls_id','MASKBITS'])
        i=p['photo_row'][take_part]
        np.testing.assert_array_equal(p['ls_id'][take_part],t['ls_id'][i])
        for a,b in [('native_row','row'),('MASKBITS','MASKBITS')]:
            p[a][take_part]=t[b][i]
    p['row']=p['native_row']
    enrich(p)
    p['use_w1']=w1_mask(p)
    z=predict(p,models,workers)
    atomic_npz(ROOT/'GD1_final_a.npz',**z)
    ii=z['row']
    observed=p['mu'][ii]
    point=z['mu'][:,2]
    edges,mass=z['mu_edges'],z['mass']
    cdf=lambda cut:histogram_cdf(edges,mass,cut)
    broad=cdf(15)-cdf(10+5*np.log10(5))
    records=[]
    for group in ('thin','cocoon','all'):
        for lo,hi in [(-np.inf,np.inf),(-40,-30),(-30,-20),(-20,-10)]:
            member=(p['phi1']>=lo)&(p['phi1']<hi)
            if group!='all':
                member&=p['group']==group
            ok=member[ii]
            for window in sorted(set([*WIDTHS,.1])):
                bottom,top=observed+5*np.log10(1-window),observed+5*np.log10(1+window)
                within=cdf(top)-cdf(bottom)
                records.append(dict(group=group,phi_lo=lo,phi_hi=hi,n=int(member.sum()),
                    supported=int(ok.sum()),relative_window=window,
                    broad_hard=int((ok&(point>=10+5*np.log10(5))&(point<15)).sum()),
                    broad_pdf=float(broad[ok].sum()),narrow_hard=int((ok&(point>=bottom)&(point<=top)).sum()),
                    narrow_pdf=float(within[ok].sum())))
    pd.DataFrame(records).to_csv(ROOT/'tables/gd1_appendix_windows.csv',index=False)


def seam_side(p,rows,side,identity):
    ids=p[f'{side}_ls_id'][rows]
    found=np.zeros(len(rows),bool)
    caches=[]
    ra,dec=p['RA'][rows],p['DEC'][rows]
    for stamp in sorted((FROZEN/'native').glob(f'{side}_*/complete.json')):
        part=stamp.parent.name
        lo,bot,hi,top=tile_bounds(part.split('_',1)[1]+'.fits')
        if not np.any((np.mod(ra-lo+.018,360)<hi-lo+.036)&(dec>=bot-.018)&(dec<=top+.018)&~found):
            continue
        src=stamp.with_name('photometry.npz')
        meta=doc(stamp)
        x=read(src,['ls_id'])['ls_id']
        j=match(x,ids)
        use=(j>=0)&~found
        if not use.any():
            continue
        q=take(read(src,['ls_id','source_id','MASKBITS','row','TYPE','flux','flux_ivar','mw_transmission']),j[use])
        q['partition']=np.full(use.sum(),part)
        q=native(meta['binding']['source']['path'],q)
        for k in ('flux','flux_ivar','mw_transmission'):
            np.testing.assert_array_equal(q[k],p[f'{side}_{k}'][rows[use]])
        q.update(position=np.flatnonzero(use),identity=identity[rows[use]],north=np.full(use.sum(),side=='north'))
        caches.append(q)
        found|=use
    assert found.all(),(side,int((~found).sum()))
    out={k:np.concatenate([q[k] for q in caches]) for k in caches[0]}
    out=take(out,np.argsort(out['position']))
    out['use_w1']=w1_mask(out)
    return out


def seam(models,workers,figure_cache=None):
    p,identity,n,s,rn,rs,rows,_,_=pair_inputs(models[1])
    pred={}
    for side in ('north','south'):
        q=seam_side(p,rows,side,identity)
        pred[side]=predict(q,models,workers)
    a,b=pred['north'],pred['south']
    common,j,k=np.intersect1d(a['row'],b['row'],return_indices=True)
    delta=a['mu'][j,2]-b['mu'][k,2]
    r=rs[rows]
    ledger=[]
    for lo,hi in zip(R_EDGES[:-1],R_EDGES[1:]):
        t=(r>=lo)&(r<hi)
        ok=t[common]
        values=delta[ok]
        median=np.median(values) if len(values) else np.nan
        ledger.append(dict(r_low=lo,r_high=hi,n=int(t.sum()),common=int(ok.sum()),
            north_supported=int((t&a['supported']).sum()),south_supported=int((t&b['supported']).sum()),
            joint_w1=int((t&a['use_w1']&b['use_w1']).sum()),one_w1=int((t&(a['use_w1']!=b['use_w1'])).sum()),
            blocks=len(np.unique(p['block'][rows[common[ok]]])),bias=median,
            sigma=1.4826*np.median(abs(values-median)) if len(values) else np.nan))
    summary=pd.DataFrame(ledger)
    if figure_cache is None:
        summary.to_csv(ROOT/'tables/north_south_seam.csv',index=False)
    else:
        old=pd.read_csv(ROOT/'tables/north_south_seam.csv')
        pd.testing.assert_frame_equal(summary,old,check_exact=False,rtol=1e-12,atol=1e-12)
        assert len(delta)==3405 and ((r[common]>=22)&(r[common]<23)).sum()==490
        atomic_npz(figure_cache,r=r[common],delta=delta,block=p['block'][rows[common]],
                   north_ls_id=p['north_ls_id'][rows[common]],south_ls_id=p['south_ls_id'][rows[common]])



if __name__=='__main__':
    require_compute()
    (ROOT/'tables').mkdir(exist_ok=True)
    arguments=context(),int(sys.argv[2])
    (gd1 if sys.argv[1]=='gd1' else seam)(*arguments)
