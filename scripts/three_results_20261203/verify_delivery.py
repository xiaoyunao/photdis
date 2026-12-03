"""Check the six single-method plots and the common parent assignments."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image
from pypdf import PdfReader

from six_figures import (CMD_COLOUR, CMD_MAG, CMD_RESIDUAL_COLOURS, FIELD_LIMITS,
                         FIELD_RESIDUAL, FIG, METHODS, ROOT, TAB)

EXPECTED={'02':'distances','04':'clusters'}


def main():
    expected={f'{m}_Fig{number}_{name}_{kind}' for m,(name,*_) in METHODS.items()
              for number,kind in EXPECTED.items()}
    assert {p.stem for p in FIG.glob('*.pdf')}==expected
    assert {p.stem for p in FIG.glob('*.png')}==expected
    for name in sorted(expected):
        document=PdfReader(FIG/(name+'.pdf'))
        assert len(document.pages)==1
        page=document.pages[0]
        assert abs(float(page.mediabox.width)*25.4/72-178)<.1
        words=' '.join(page.extract_text().split())
        method=name[0]
        assert METHODS[method][1] in words, (name,words)
        assert all(v[1] not in words for k,v in METHODS.items() if k!=method)
        assert not any(word in words for word in ('Q12','QRF','W-C1','production_C','Gaia-CM10'))
        with Image.open(FIG/(name+'.png')) as bitmap:
            assert bitmap.width in (2102,2103) and abs(bitmap.info['dpi'][0]-300)<1
            bitmap.verify()
    receipt=json.loads((TAB/'prediction_receipt.json').read_text())
    assert len(receipt)==6
    for population,n in [('fields',15000),('clusters',34045)]:
        roles=[r for r in receipt if r['role'].endswith(population)]
        assert all(r['n']==n and 0<r['supported']<=n for r in roles)
        assert {r['method'] for r in roles}==set(METHODS)
        assert len({r['mask'] for r in roles})==1
        assert all(r['max_normalization_error']<2e-7 for r in roles)
    pairs=pd.read_csv(TAB/'comparison.csv')
    assert len(pairs.query("scope=='field_gate'"))==3
    assert set(pairs.query("scope=='cluster_native' and domain=='published_lower_MS'").reference)=={'M30','M92','M13','NGC_6362'}
    ranges=json.loads((TAB/'figure_ranges.json').read_text())
    assert len(ranges)==18
    for r in ranges:
        assert r['supported']<=r['parent']
        if 'reference' in r:
            assert r['xlim']==r['ylim']==list(FIELD_LIMITS[r['reference']])
            assert r['residual']==list(FIELD_RESIDUAL)
            assert 0<=r['upper_visible']<=r['supported']
            assert 0<=r['residual_visible']<=r['supported']
        else:
            assert r['xlim']==list(CMD_COLOUR) and r['ylim']==list(CMD_MAG[r['system']])
            assert np.diff(r['ylim'])[0]==6.5
            assert r['colour_range']==list(CMD_RESIDUAL_COLOURS)
            assert 0<=r['cmd_predictions_visible']<=r['cmd_visible']<=r['parent']
        for s in ranges:
            if any(r.get(k) is not None and s.get(k)==r[k] for k in ('system','reference')):
                for key in ('residual','xlim','ylim','colour_range'):
                    assert r.get(key)==s.get(key)
    for prefix in ('figures','docs','manifests'):
        assert not (ROOT/prefix/'final_method_decision_20261203').exists()
    report=TAB/'provenance.json'
    files={}
    for folder in (TAB,FIG,ROOT/'docs/three_results_20261203',ROOT/'scripts/three_results_20261203'):
        for path in sorted(folder.iterdir()):
            if path.is_file() and path!=report and not path.name.startswith('.'):
                files[str(path.relative_to(ROOT))]=hashlib.sha256(path.read_bytes()).hexdigest()
    report.write_text(json.dumps(dict(baseline='20c1aeeff684feb0c0e7cd235a69d73134ed18f5',
         new_mixed_fits=2,new_gaia_fits=0,full_catalogue_runs=0,scientific_figures=6,files=files),indent=2)+'\n')
    print(len(files),'checked files and 6 one-page figures')


if __name__=='__main__':
    main()
