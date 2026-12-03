"""Summarize sky-block correlations and the paired structure recovery in the delivered tables."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
ROOT=Path(__file__).resolve().parents[2];TAB=ROOT/'manifests/mixed_sky_20261203'
def run():
    env=pd.read_csv(TAB/'block_environment.csv.gz')
    summary=[]
    for role in ['fixed_review_fields','development_fields']:
        rows=pd.read_csv(TAB/f'sky_{role}_sky_blocks.csv.gz')
        for tag,r in rows.groupby('pair'):
            m=tag.split('__')[0];x=r.merge(env[(env.model==m)&(env.role==role)],on='block',suffixes=('','_env'),validate='one_to_one')
            x=x[(x.n>=32)&(x.ess>=8)]
            for key in ['median_angle10_deg','depth_r_5sigma','spec_fraction','north','gaia10']+[k for k in x if k.startswith('parent_rate_')]:
                xx=x.dropna(subset=[key,'gain']);ok=len(xx)>=3 and xx[key].nunique()>1 and xx.gain.nunique()>1
                summary.append(dict(role=role,contrast=tag,quantity=key,blocks=len(xx),spearman_rho=spearmanr(xx[key],xx.gain).statistic if ok else np.nan))
    pd.DataFrame(summary).to_csv(TAB/'block_associations.csv',index=False)
    q=pd.read_csv(TAB/'mixed_footprint.csv.gz')
    v=[dict(model=name,n=g.parent.sum(),standardized_fraction=np.average(g.weighted_fraction,weights=g.parent)) for name,g in q.groupby('model')]
    pd.DataFrame(v).to_csv(TAB/'footprint_summary.csv',index=False)
if __name__=='__main__':run()
