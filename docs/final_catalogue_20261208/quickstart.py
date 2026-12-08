"""Read a final-A FITS sweep and the matching posterior for one source."""
import argparse
from pathlib import Path

import fitsio
import numpy as np


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fits_sweep',type=Path)
    parser.add_argument('fits_row',type=int,help='zero-based row in the FITS table')
    args=parser.parse_args()
    with fitsio.FITS(str(args.fits_sweep)) as handle:
        table=handle['PHOTDIS']
        if not 0<=args.fits_row<table.get_nrows():
            parser.error('FITS row is outside the sweep')
        source=table.read(rows=[args.fits_row])[0]
        posterior=(args.fits_sweep.parent/table.read_header()['PDFREL']).resolve()
    print('Legacy ID:',source['LS_ID'],'route:',source['ROUTE'])
    if source['HAS_PDF']:
        j=int(source['PDF_ROW'])
        with np.load(posterior,allow_pickle=False) as z:
            assert args.fits_row==z['row'][j] and z['ls_id'][args.fits_row]==source['LS_ID']
            mass=z['mass'][j]
            edges=z['mu_left'][j]+float(z['mu_step'])*np.arange(len(mass)+1)
        dist_edges=10**((edges-10)/5)
        print('Median kpc:',source['DIST_KPC'],'-68%:',source['DIST_ERR_LO_KPC'],
              '+68%:',source['DIST_ERR_HI_KPC'])
        print('Distance bin edges (kpc):',dist_edges)
        print('Posterior mass:',mass)
    else:
        print('This source has no supported distance PDF.')


if __name__=='__main__':
    main()
