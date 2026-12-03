"""Validate the compact delivery against the full-source checks and bind its files."""
import hashlib
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd
from PIL import Image
from pypdf import PdfReader

from plates import ROOT, FIG, TAB, GROUP, C, METHODS, SYSTEMS


def check():
    validation = json.loads((TAB/'prediction_validation.json').read_text())
    assert validation['members'] == 34045 and validation['cap'] == 8000
    assert validation['switched'] == 111 and len(validation['products']) == 9
    assert all(row['max_normalization_error'] < 2e-6 for row in validation['products'])
    roster = pd.read_csv(TAB/'cluster_roster.csv.gz').set_index('ls_id')
    assert roster.index.is_unique and set(roster.system) == set(SYSTEMS)
    lower = roster[(roster.phase=='lower_MS') & roster.common_observed_r.between(20,21,inclusive='left')]
    production = pd.read_csv(TAB/f'cluster_{C}_plot.csv.gz',usecols=['ls_id'])
    lower = lower.loc[lower.index.isin(production.ls_id)]
    assert len(lower) == 9936 and lower.switched.sum() == 3
    for role, n in [('development_fields',5000),('fixed_review_fields',15000)]:
        p = pd.read_csv(TAB/f'{role}_plot_roster.csv.gz').set_index('ls_id')
        assert p.index.is_unique and len(p) == n
        arms = {}
        for name in METHODS+['W-C1']:
            z = pd.read_csv(TAB/f'{role}_{name}_plot.csv.gz').set_index('ls_id')
            assert z.index.equals(p.index) and np.array_equal(z.supported,z.mu50.notna())
            arms[name] = z
        switch = (p.common_observed_r < 21) & p.q12 & arms['W-C1'].supported
        np.testing.assert_array_equal(switch,p.switched)
        np.testing.assert_allclose(arms['R_prod'].mu50,np.where(switch,arms['W-C1'].mu50,arms[C].mu50),equal_nan=True)
        assert (arms['R_prod'].supported == (switch|arms[C].supported)).all()
    decision = pd.read_csv(TAB/'adoption_decisions.csv')
    passed = decision[(decision.cohort=='current') & decision.selection.isin([f'CM__{C}',f'R_prod__{C}'])]
    assert len(passed)==4 and (passed.gate=='pass').all()
    boundary = pd.read_csv(TAB/'route_and_boundary.csv').query("group == 'all'")
    assert len(boundary)==6 and (boundary[boundary.low>=21].routed==0).all()
    cap = pd.read_csv(TAB/'weighted_cap_replay.csv')
    assert len(cap)==8 and cap.n.sum()>3000
    figures = {}
    for name,count in [('Field_distance_comparison_atlas',19),('Cluster_sequence_comparison_atlas',22),('Advisor_comparison_overview',1)]:
        pdf=PdfReader(FIG/(name+'.pdf'))
        assert len(pdf.pages)==count
        for page in pdf.pages:
            assert abs(float(page.mediabox.width)*25.4/72-178)<.1
            visible = page.extract_text()
            assert len(visible)>70
            assert not re.search(r'\b(?:Q12|W1|W2|CM|R_prod|production_C|Mix-CM10|W-C1)\b',visible),name
        figures[name]=count
    pngs=list(FIG.rglob('*.png'))
    assert len(pngs)==sum(figures.values())
    for path in pngs:
        with Image.open(path) as im:
            assert im.width in (2102,2103) and abs(im.info['dpi'][0]-300)<1
            im.verify()
    scientific = list((TAB/'figure_data').glob('*.npz'))
    assert len(scientific)>=38
    for path in scientific:
        with np.load(path,allow_pickle=False) as data:
            assert len(data.files)>0
    docs=ROOT/'docs'/GROUP
    for path in [*docs.glob('*.md'),FIG/'README.md']:
        for link in re.findall(r'\[[^\]]+\]\(([^)]+)\)',path.read_text()):
            if '://' not in link:
                destination = (path.parent/link.split('#')[0]).resolve()
                if destination != TAB/'provenance.json':
                    assert destination.exists(),(path,link)
    resource=json.loads((TAB/'resource_usage.json').read_text())
    assert not resource['unfinished'] and resource['jobs']>=3
    outputs={}
    target=TAB/'provenance.json'
    for root in (TAB,FIG,docs,ROOT/'scripts'/GROUP):
        for path in sorted(root.rglob('*')):
            if path.is_file() and path!=target and '__pycache__' not in path.parts and not path.name.startswith('.'):
                outputs[str(path.relative_to(ROOT))]=hashlib.sha256(path.read_bytes()).hexdigest()
    target.write_text(json.dumps(dict(baseline='ea1699c821e1a1db6ae17a6389ab07d6b966299d',
        nersc='/pscratch/sd/y/yunao/photdis_pipeline/data/'+GROUP, new_fits=0, new_catalogue_runs=0,
        figures=figures, panel_pngs=len(pngs), rendered_pages_reviewed=42, cluster_replay=validation,
        targeted_tests=15, resources=resource, sha256=outputs),indent=2)+'\n')
    print(f'{len(outputs)} bound files; {sum(figures.values())} PDF pages; {len(pngs)} PNGs')


if __name__=='__main__':
    check()
