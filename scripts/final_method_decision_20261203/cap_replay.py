"""Reconcile the published cap scores (original sampling weights) to the full-source export."""
import numpy as np
import pandas as pd
from plates import TAB, ROOT, C
from photdis_closeout_common import quantile


def main():
    old = pd.read_csv(ROOT/'manifests/mixed_sky_20261203/cluster_20_21.csv')
    previous = old[(old.base == C) & old.candidate.isin(['CM', 'Mix-CM10'])].drop_duplicates(['candidate', 'system'])
    assert len(previous) == 8
    members = pd.read_csv(TAB/'cluster_roster.csv.gz').set_index('ls_id')
    cap = pd.read_csv(TAB/'cluster_cap_weights.csv.gz').set_index('ls_id')
    assert cap.index.is_unique and len(cap) == members.old_review.sum() == 8000
    data = members.join(cap[['weight']], how='inner', validate='one_to_one')
    results = []
    for model, group in previous.groupby('candidate'):
        candidate = pd.read_csv(TAB/f'cluster_{model}_plot.csv.gz').set_index('ls_id')
        base = pd.read_csv(TAB/f'cluster_{C}_plot.csv.gz').set_index('ls_id')
        matches = data[data.index.isin(candidate.index) & data.index.isin(base.index)]
        for row in group.itertuples():
            subset = matches[(matches.system == row.system) & matches.common_observed_r.between(20,21,inclusive='left')]
            assert len(subset) == row.common
            record = dict(model=model, system=row.system, n=len(subset))
            for role, arm in [('candidate',candidate), ('base',base)]:
                selected = arm.loc[subset.index]
                delta = (selected.mu50 - subset.mu).to_numpy()
                w = subset.weight.to_numpy()
                stats = dict(bias=quantile(delta,w,[.5])[0], window=np.average(selected.window,weights=w),
                             p_lt1kpc=np.average(selected.near,weights=w), logscore=np.average(selected.score,weights=w))
                for key, value in stats.items():
                    column = role+'_'+key
                    np.testing.assert_allclose(value, getattr(row,column), rtol=1e-6, atol=2e-6)
                    record[column] = value
                    record[column+'_minus_archived'] = value-getattr(row,column)
            results.append(record)
    pd.DataFrame(results).to_csv(TAB/'weighted_cap_replay.csv', index=False)


if __name__ == '__main__':
    main()
