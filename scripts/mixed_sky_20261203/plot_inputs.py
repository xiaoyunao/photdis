"""Paper figure inputs on explicitly paired field, system and stream members."""
import numpy as np
import pandas as pd
from mixed_common import *
from evaluation import arms,OPT
from photdis_closeout_common import quantile,ess
from unified_sample_production import histogram_cdf

def mechanism():
    require_compute()
    target=pd.read_csv(TAB/'mechanism_targets.csv');pdf=[]
    for role,ss in target.groupby('role'):
        p=roster(role);z=arms(role,p,OPT[:2])
        for row in ss.itertuples():
            for name,a in z.items():
                j=np.searchsorted(a['row'],row.row)
                assert a['row'][j]==row.row and p['ls_id'][row.row]==row.ls_id
                e=a['mu_edges'][j];h=a['mass'][j]
                for k in np.flatnonzero(h):pdf.append(dict(target=row.ls_id,model=name,mu=(e[k+1]+e[k])/2,probability=h[k]))
    pd.DataFrame(pdf).to_csv(TAB/'mechanism_distances.csv.gz',index=False)
def sequences():
    require_compute()
    seq=[]
    for role in ['fixed_review_fields','fixed_review_clusters']:
        p=roster(role);z=arms(role,p,OPT);ref=p['mu'] if role.endswith('clusters') else p['label_mu']
        groups=p['system'] if role.endswith('clusters') else np.repeat('field',len(ref))
        same=np.isfinite(ref)&np.logical_and.reduce([x['supported'] for x in z.values()])
        for group in np.unique(groups):
            for lo in np.arange(13,21,.25):
                ii=np.flatnonzero((groups==group)&same&(p['common_observed_r']>=lo)&(p['common_observed_r']<lo+.25))
                if not len(ii):continue
                w=p['weight'][ii]
                for name,a in z.items():
                    j=np.searchsorted(a['row'],ii);delta=a['mu'][j,2]-ref[ii]
                    qq=quantile(delta,w,[.16,.5,.84])
                    near=histogram_cdf(a['mu_edges'][j],a['mass'][j],10.)
                    seq.append(dict(group=group,model=name,lo=lo,hi=lo+.25,n=len(ii),ess=ess(w),p16=qq[0],median=qq[1],p84=qq[2],tail=np.average(abs(delta)>1,weights=w),p_lt1kpc=np.average(near,weights=w)))
    pd.DataFrame(seq).to_csv(TAB/'paired_sequences.csv.gz',index=False)
def run():
    require_compute()
    if not (TAB/'mechanism_distances.csv.gz').is_file():mechanism()
    if not (TAB/'paired_sequences.csv.gz').is_file():sequences()
    p=roster('GD-1');z=arms('GD-1',p,['Gaia-CM10','Mix-CM10',*SKY]);stream=[];membership=[]
    train_blocks=np.unique(read(ROOT/'rosters/training.npz',['sky_block'])['sky_block'])
    for parent,child in zip(['Gaia-CM10','Mix-CM10'],SKY):
        for name in (parent,child):
            a=z[name];i=a['row'];ref=p['mu'][i];phi=p['phi1'][i];dm=a['mu'][:,2]-ref
            bins=np.arange(-10.,5.001,.15)
            cdf=np.array([histogram_cdf(a['mu_edges'],a['mass'],ref+x) for x in bins]).T
            hist=np.diff(cdf,axis=1);win=histogram_cdf(a['mu_edges'],a['mass'],ref+.5)-histogram_cdf(a['mu_edges'],a['mass'],ref-.5)
            for j,row in enumerate(i):
                membership.append(dict(model=name,ls_id=p['ls_id'][row],phi1=phi[j],group=p['group'][row],whole_block_held=p['sky_block'][row] not in train_blocks,reference_mu=ref[j],delta_mu=dm[j],window_mass=win[j]))
            for lo in np.arange(-50,5,2.5):
                mask=(phi>=lo)&(phi<lo+2.5)
                for j,mass in enumerate(hist[mask].sum(0)):
                    stream.append(dict(model=name,phi_low=lo,phi_high=lo+2.5,delta_low=bins[j],delta_high=bins[j+1],n=mask.sum(),mass=mass))
    pd.DataFrame(stream).to_csv(TAB/'stream_density.csv.gz',index=False);pd.DataFrame(membership).to_csv(TAB/'stream_members.csv.gz',index=False)
if __name__=='__main__':
    import sys
    {'mechanism':mechanism,'sequences':sequences,'all':run}[sys.argv[1] if len(sys.argv)>1 else 'all']()
