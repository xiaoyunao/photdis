#!/usr/bin/env python3
"""Render only the two original native training-Hess panels from archived tables.

Data: xiaoyunao/photdis commit 317d16f9c97760c12c098d029f76ebbed46f20e1.
Same histogram cells, normalization, sequences, marks, colors, and typography as
scripts/science_closeout_figures.py::sequence. No inference or sample changes.
Usage: python make_training_hess_v9.py --data-dir PATH --output-dir PATH
"""
import argparse
import csv
import json
import hashlib
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np

BLUE = '#1f77b4'
GREEN = '#2ca02c'
ORANGE = '#ff8c00'
STYLE = {
    'font.family': 'DejaVu Sans', 'font.size': 13, 'axes.labelsize': 17,
    'axes.titlesize': 18, 'xtick.labelsize': 13, 'ytick.labelsize': 13,
    'legend.fontsize': 12, 'figure.dpi': 140, 'savefig.dpi': 300,
    'figure.facecolor': 'white', 'savefig.facecolor': 'white',
    'axes.grid': True, 'grid.alpha': .22, 'axes.axisbelow': True,
}
SYSTEMS = ('NGC_6362','NGC_6723','NGC_6809_M55','M5','M30','M13','M92')
NAMES = dict(zip(SYSTEMS,('NGC 6362','NGC 6723','M55','M5','M30','M13','M92')))

def read(path):
    with open(path, newline='') as fp:
        return list(csv.DictReader(fp))

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    here = Path(__file__).resolve().parent
    parser.add_argument('--data-dir', type=Path,
                        default=here.parent/'evidence/science_closeout_20261120')
    parser.add_argument('--output-dir', type=Path, default=here.parent/'figures')
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    h = read(args.data_dir/'training_hess.csv')
    s = read(args.data_dir/'sequence.csv')
    joint = [r for r in s if r['axis']=='Mr' and int(r['n'])>=20]
    palette = [BLUE,ORANGE,GREEN,'#9467bd','#8c564b','#d62728','#4c78a8']
    with plt.rc_context(STYLE):
        fig, axes = plt.subplots(1,2,figsize=(10.8,5.1),layout='constrained')
        for k, side in enumerate(('south','north')):
            ux = np.linspace(-.25,1.55,73)
            uy = np.linspace(1,10,73)
            hist = np.zeros((72,72))
            for row in h:
                if row['native'] != side:
                    continue
                i = np.abs(ux-float(row['gr_lo'])).argmin()
                j = np.abs(uy-float(row['Mr_lo'])).argmin()
                hist[i,j] = int(row['labels'])
            ax = axes[k]
            art = ax.pcolormesh(ux,uy,np.ma.masked_equal(hist.T,0),cmap='viridis',
                               norm=LogNorm(1,max(2,hist.max())),rasterized=True)
            for system, c in zip(SYSTEMS,palette):
                rows = sorted([r for r in joint if (r['system'],r['side'])==(system,side)],
                              key=lambda r:float(r['Mr']))
                if rows:
                    ax.plot([float(r['gr']) for r in rows],[float(r['Mr']) for r in rows],
                            'o-',color=c,lw=1.5,ms=4,label=NAMES[system])
            ax.set(xlabel=r'$(g-r)_0$',ylabel=r'$M_r$',ylim=(9.5,1.5),
                   xlim=(-.15,1.35),title={'south':'DECam','north':'BASS/MzLS'}[side])
            ax.legend(loc='lower left',fontsize=9)
            fig.colorbar(art,ax=ax,pad=.02,label='Training labels per cell')
        for ext in ('png','pdf'):
            fig.savefig(args.output_dir/f'training_hess_v9.{ext}',dpi=300,
                        bbox_inches='tight',pad_inches=.16)
        plt.close(fig)
    source_hash = {p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                   for p in [args.data_dir/'training_hess.csv', args.data_dir/'sequence.csv']}
    (args.output_dir/'training_hess_v9_provenance.json').write_text(json.dumps({
        'commit':'317d16f9c97760c12c098d029f76ebbed46f20e1',
        'source':'scripts/science_closeout_figures.py::sequence',
        'inputs_sha256':source_hash,
        'panels':'Two original native training-Hess panels; original third summary panel omitted.',
        'sample':'axis=Mr; n>=20; member-bin medians and label histogram unchanged.',
        'normalization':'Separate logarithmic label-count scales as in original panels.',
        'geometry':'10.8 by 5.1 inch canvas with two panels; tight bounding box prevents text clipping.'
    },indent=2)+'\n')

if __name__=='__main__':
    main()
