"""Summarize sky-block correlations and the paired structure recovery in the delivered tables."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
ROOT=Path(__file__).resolve().parents[2];TAB=ROOT/'manifests/mixed_sky_20261203'
def run():
    headlines=[];systems=[];streams=[]
    for stage in ['cache','factor','sky','auxiliary']:
        for role in ['development_fields','fixed_review_fields']:
            metrics=pd.read_csv(TAB/f'{stage}_{role}_statistics.csv.gz')
            for case in json.loads((TAB/f'{stage}_{role}_decision.json').read_text()):
                rows=metrics[(metrics.selection==case['selection'])&(metrics.reference=='chosen')]
                allrow=rows[rows.domain=='all'].iloc[0]
                item=dict(stage=stage,role=role,contrast=case['selection'],global_cells=case.get('global_cells',0),blocks=case.get('global_blocks'),global_gain=case.get('global_gain'),lower95=case.get('global_low95'),upper95=case.get('global_high95'),gate=case['gate'],chosen_n=allrow.common_n,chosen_ess=allrow.ess,chosen_gain=allrow.get('gain'))
                for group in ['ordinary_dwarf','faint_20_21']:
                    r=rows[rows.domain==group].iloc[0]
                    for k in ['common_n','base_tail','candidate_tail','tail_change_high95','abs_bias_worsening','base_bias_mu','candidate_bias_mu']:
                        item[group+'_'+k]=r.get(k)
                headlines.append(item)
        if stage=='auxiliary':continue
        z=pd.read_csv(TAB/f'{stage}_fixed_review_clusters_systems.csv.gz')
        systems.append(z[z.domain=='20-21'].copy().assign(stage=stage))
        if stage!='cache':
            z=pd.read_csv(TAB/f'{stage}_GD-1_systems.csv.gz')
            streams.append(z[z.domain.isin(['all','whole_block_held','member_held_training_block'])].copy().assign(stage=stage))
    pd.DataFrame(headlines).to_csv(TAB/'field_decisions.csv',index=False)
    pd.concat(systems).to_csv(TAB/'cluster_20_21.csv',index=False)
    pd.concat(streams).to_csv(TAB/'stream_recovery.csv',index=False)
    baseline=streams[0].query("candidate=='Mix-CM10' and base=='Gaia-CM10'").set_index(['system','domain']).parent
    members=pd.read_csv(TAB/'stream_members.csv.gz');complete=[]
    for name,frame in members.groupby('model'):
        for group in ['all','thin','cocoon']:
            for domain in ['all','whole_block_held','member_held_training_block']:
                v=frame if group=='all' else frame[frame.group==group]
                if domain!='all':v=v[v.whole_block_held==(domain=='whole_block_held')]
                n=sum(int(baseline.loc[k,domain]) for k in (['thin','cocoon'] if group=='all' else [group]))
                hit=int((abs(v.delta_mu)<=.5).sum())
                complete.append(dict(model=name,group=group,domain=domain,parent=n,supported=len(v),point_recovered=hit,
                    supported_mean_window=v.window_mass.mean(),sum_window_mass=v.window_mass.sum(),
                    recovered_per_parent=hit/n if n else np.nan,assigned_mass_per_parent=v.window_mass.sum()/n if n else np.nan))
    pd.DataFrame(complete).to_csv(TAB/'stream_full_parent.csv',index=False)
    env=pd.read_csv(TAB/'block_environment.csv.gz')
    summary=[]
    for role in ['fixed_review_fields','development_fields']:
        rows=pd.read_csv(TAB/f'sky_{role}_sky_blocks.csv.gz')
        for tag,r in rows.groupby('pair'):
            m=tag.split('__')[0];x=r.merge(env[(env.model==m)&(env.role==role)],on='block',suffixes=('','_env'),validate='one_to_one')
            x=x[(x.n>=32)&(x.ess>=8)]
            for key in ['median_angle10_deg','depth_r_5sigma','spec_fraction','north','gaia10']+[k for k in x if k.startswith('parent_rate_')]:
                for response in ['gain','median_delta_resid']:
                    xx=x.dropna(subset=[key,response]);ok=len(xx)>=3 and xx[key].nunique()>1 and xx[response].nunique()>1
                    summary.append(dict(role=role,contrast=tag,response=response,quantity=key,blocks=len(xx),spearman_rho=spearmanr(xx[key],xx[response]).statistic if ok else np.nan))
    pd.DataFrame(summary).to_csv(TAB/'block_associations.csv',index=False)
    q=pd.read_csv(TAB/'mixed_footprint.csv.gz')
    v=[dict(model=name,n=g.parent.sum(),standardized_fraction=np.average(g.weighted_fraction,weights=g.parent)) for name,g in q.groupby('model')]
    pd.DataFrame(v).to_csv(TAB/'footprint_summary.csv',index=False)
if __name__=='__main__':run()
