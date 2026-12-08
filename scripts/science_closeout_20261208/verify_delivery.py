"""Check the compact tables and figure delivery against the frozen study design."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd
from PIL import Image

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'manifests/science_closeout_20261208'
FIGS=ROOT/'figures/science_closeout_20261208'


def load(name):
    return json.loads((BASE/name).read_text())


def closed_matrices():
    count=0
    with np.load(BASE/'distance_selection_matrices.npz') as p:
        for reference in ('specdis','spdist'):
            for sample in ('empirical','disk_rich','halo_rich'):
                key=f'{reference}_{sample}'
                joint=p[key]
                assert joint.shape==(4,6,8,9) and (joint>=0).all()
                for resolution,dim in [('forward',-1),('reverse',(-3,-2))]:
                    norm=np.nansum(p[f'{key}_{resolution}'],axis=dim)
                    np.testing.assert_allclose(norm[norm>0],1,atol=1e-10)
                    count+=1
    return count


def verify():
    inputs=load('inputs.json')
    frames={}
    for role,n in [('reference',85693),('coverage',275757)]:
        checks=load(role+'_prediction_chunks.json')
        n_calc=sum(x['n'] for x in checks)
        n_pdf=sum(x['supported'] for x in checks)
        assert n_calc==inputs[role]['n']==n
        frames[role]=dict(n=n_calc,pdfs=n_pdf,reused=sum(x['reused'] for x in checks))
    assert load('reference_independence.json')['overlap']=={'identity':0,'ls_id':0}
    application=pd.read_csv(BASE/'application_coverage.csv')
    row=application[(application.domain=='all')&(application.input=='all')].iloc[0]
    assert row.sample_n==frames['coverage']['n'] and row.supported==frames['coverage']['pdfs']
    assert row.w1_used+row.w1_head_unsupported==row.w1_qualified
    np.testing.assert_allclose(row.standardized_parent,293399980,atol=.02)
    shells=row.filter(regex='^pdf_d_.+_count$').to_numpy(dtype=float)
    np.testing.assert_allclose(shells.sum(),row.standardized_pdf_count,rtol=1e-6)
    ref=pd.read_csv(BASE/'external_validation.csv')
    assert ((ref.common<=ref.supported)&(ref.supported<=ref.requested)&(ref.requested<=ref.parent)).all()
    stream=load('streaming_check.json')
    assert stream['n']==11848 and stream['original']==stream['replay']
    prior=load('prior_sensitivity_receipt.json')
    assert prior['n']==1024 and max(prior['p0_replay'])<=1e-7
    assert load('prior_design.json')['pilot']==128
    q=pd.read_csv(BASE/'prior_source_response.csv.gz')
    assert len(q.ls_id.unique())==1024
    np.testing.assert_array_equal(q.sensitive,(q.S_mu>=.5)|(q.S_5>=.20))
    for s in ('P0','Ppop','Phalf','Pdouble'):
        branch=q[[s+'_prob_'+k for k in ('high_gravity','low_gravity','intermediate')]]
        np.testing.assert_allclose(branch.sum(1),1,atol=1e-10)
        assert (q[s+'_width68']>=0).all()
    migration=closed_matrices()
    m=pd.read_csv(BASE/'distance_selection_response.csv')
    np.testing.assert_allclose(m.estimate,m.weighted_numerator/m.weighted_denominator,atol=1e-10)
    gd=pd.read_csv(BASE/'gd1_appendix_windows.csv')
    x=gd[(gd.group=='all')&(gd.relative_window==.1)&np.isneginf(gd.phi_lo)].iloc[0]
    assert x.n==262 and x.supported>=x.broad_hard>=0
    a=pd.read_csv(BASE/'north_south_seam.csv')
    assert a.common.sum()>3400 and (a.common<=a.n).all()
    bench=load('production_benchmark.json')
    assert bench['validation_rows']==256 and len(bench['partitions'])==3
    assert all(r['n']==sum(r['states']) for r in bench['partitions'])
    figures={}
    for png in sorted(FIGS.glob('*.png')):
        pdf=png.with_suffix('.pdf')
        with Image.open(png) as im:
            np.testing.assert_allclose(im.info['dpi'],[300,300],atol=.1)
            dims=im.size
        info=subprocess.check_output(['pdfinfo',str(pdf)],text=True)
        pages=next(int(l.split()[-1]) for l in info.splitlines() if l.startswith('Pages:'))
        assert pages==1
        figures[png.stem]=dict(pixels=dims,formats=['PNG at 300 dpi','PDF'])
    assert len(figures)==3
    records={str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest()
             for p in sorted([*BASE.iterdir(),*FIGS.iterdir()]) if p.is_file() and p.name!='delivery_validation.json'}
    result=dict(frames=frames,prior_n=len(q),normalized_migration_matrices=migration,figures=figures,
                sha256=records)
    (BASE/'delivery_validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='sha256'},indent=2))


if __name__=='__main__':
    verify()
