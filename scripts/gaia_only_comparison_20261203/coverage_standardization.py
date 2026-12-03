"""Standardize the footprint support estimates to the known hemisphere and magnitude counts."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd


def run(directory):
    counts=pd.read_csv(directory/'cmd_coverage.csv.gz')
    counts=counts[counts.layer=='cmd_parent'].copy()
    cut=np.array([-np.inf,16,18,20,21,22,23])
    labels=[f'r:{int(lo) if np.isfinite(lo) else "-inf"}:{int(hi)}' for lo,hi in zip(cut[:-1],cut[1:])]
    counts['domain']=pd.cut(counts.r_low,cut,right=False,labels=labels)
    exact=counts.groupby(['side','domain'],observed=True).n.sum().rename('exact_parent').reset_index().rename(columns={'side':'hemisphere'})
    assert exact.exact_parent.sum()==293399980
    rows=pd.read_csv(directory/'footprint_w1_coverage.csv')
    cells=rows.merge(exact,on=['hemisphere','domain'],validate='many_to_one')
    cells['supported_estimate']=cells.fraction*cells.exact_parent
    receipt=[]
    for model,c in cells.groupby('model'):
        assert len(c)==12 and c.exact_parent.sum()==293399980
        raw=rows[(rows.model==model)&(rows.hemisphere=='both')&(rows.domain=='all')].iloc[0]
        receipt.append(dict(model=model,exact_parent=c.exact_parent.sum(),design_weight_total=raw.represented_parent,
                     design_fraction=raw.fraction,standardized_fraction=c.supported_estimate.sum()/c.exact_parent.sum(),
                     standardized_count_estimate=c.supported_estimate.sum()))
    pd.DataFrame(receipt).to_csv(directory/'footprint_standardization.csv',index=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('table_dir',type=Path)
    run(parser.parse_args().table_dir)
