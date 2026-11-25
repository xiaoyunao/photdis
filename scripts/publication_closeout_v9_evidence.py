#!/usr/bin/env python3
"""Create a source-bound numerical ledger and manuscript figure inventory."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'publication_closeout_v9'
EVIDENCE='317d16f9c97760c12c098d029f76ebbed46f20e1'
PRODUCTION='8706940843975e9f9af657ea298aa5b7c94f64bc'


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(p):
    with p.open() as f:return list(csv.DictReader(f))


def write(p,rows):
    keys=list(dict.fromkeys(k for row in rows for k in row))
    with p.open('w') as f:
        w=csv.DictWriter(f,fieldnames=keys,lineterminator="\n");w.writeheader();w.writerows(rows)


def ledger():
    sources={
      'manifests/v3_final/science/paired_bootstrap.csv':'Table benchmark; Conclusions',
      'manifests/v3_final/science/population.csv':'Table retention benchmark',
      'manifests/science_validation_20261118/definitions/selection_chemistry.csv':'Table retention expanded',
      'manifests/science_closeout_20261120/sequence.csv':'Table training transfer',
      'manifests/cluster_depth_20261120/results/paired.csv':'Same-source MIST',
      'manifests/science_closeout_20261120/gd1_counts.csv':'GD-1; Conclusions',
      'manifests/science_closeout_20261120/environment_metrics.csv':'Table extinction',
      'manifests/science_closeout_20261120/environment_flow.csv':'Extinction attrition',
      'manifests/science_closeout_20261120/core_counts.csv':'Table domains',
      'manifests/science_closeout_20261120/production_marginals.csv':'Table domains; Conclusions',
    }
    for f in (ROOT/'manifests/science_closeout_20261120/signed').glob('*/*.csv'):
        sources[str(f.relative_to(ROOT))]='Faint power; Section reach'
    rows=[]
    identifiers=set('system side axis stratum region science r_bin field r_lo group phi1_lo phi1_hi source reference stage population observable tier method model subset metric statistic native dimension bin lo hi ref_lo ref_hi cohort color block_nside event scenario'.split())
    for path,location in sources.items():
        file=ROOT/path
        for j,row in enumerate(read(file)):
            context={k:v for k,v in row.items() if k in identifiers}
            for name,value in row.items():
                if name in identifiers or not value:continue
                try:float(value)
                except ValueError:continue
                unit='relative fraction' if name in ('bias','nmad','median_relative','nmad_relative','retention','retention_from_parent','retention_from_supported') and ('/population.csv' in path or 'selection_chemistry' in path) else 'mag' if any(k in name for k in ('bias','mu','crps','width','shift')) else (
                     'natural log density' if 'log' in name else 'source-defined')
                denominator={k:v for k,v in row.items() if k in ('n','N','parent','supported','supported_n',
                    'parent_n','qualified','registered','evaluated','blocks','n_blocks','replicates')}
                uncertainty=('paired spatial blocks; lo95/hi95 and block_nside' if 'bootstrap' in path else
                    '600 paired spatial block draws; center CRPS and reference-convolved log score' if 'environment_metrics' in path else
                    'conditional signed selection; field/block correlated offsets' if '/signed/' in path else
                    'source-defined estimator; reference-center coverage includes reference uncertainty')
                rows.append(dict(scientific_quantity=name,value=value,unit=unit,context=json.dumps(context,sort_keys=True),
                     numerator=value if name in ('selected','hard_5_10','hard_10pct') else '',
                     denominator=json.dumps(denominator,sort_keys=True),distance_basis=
                     'hard/median: predicted median; pdf: integrated mass; ref_lo/hi: reference distance',
                     evidence_commit=EVIDENCE,production_commit=PRODUCTION,uncertainty_definition=uncertainty,
                     input_path=path,input_sha256=sha(file),csv_data_row_1based=j+1,paper_location=location))
    write(OUT/'numbers_and_denominators.csv',rows)
    return len(rows)


def figures(paper):
    provenance=(paper/'notes/SOURCE_PROVENANCE_V9.md').read_text()
    table=[]
    for line in provenance.splitlines():
        if not re.match(r'\| \d+ ',line):continue
        columns=[x.strip() for x in line.strip('|').split('|')]
        num=int(columns[0]);name=columns[1].strip(chr(96))
        path=paper/'figures'/name
        table.append(dict(number=num,placement='main' if num<=7 else 'appendix',figure=name,
                   pdf_sha256=sha(path),bytes=path.stat().st_size,source=columns[2],
                   redraw_status='repository renderer available' if num in (1,4) else
                       'v9 script and inputs available' if num==5 else
                       'v8 portable renderer missing; original PDF and source map preserved',
                   source_archive_sha256=sha(Path('/Users/yunaoxiao/Downloads/Photdis_AASTeX_v9_source.zip'))))
    assert len(table)==11
    existing = OUT/'figure_provenance.csv'
    if existing.exists():
        prior = {r['figure']:r for r in read(existing)}
        for row in table:
            old = prior.get(row['figure'], {})
            for key in ('exact_repository_pdf','original_science_renderer','original_science_inputs'):
                row[key] = old.get(key,'')
            if old.get('exact_repository_pdf'):
                row['redraw_status'] = 'exact repository export matched; original science renderer retained'
            elif int(row['number']) != 5:
                row['redraw_status'] = 'scientific inputs recovered; v8 exact display-composition script unavailable'
    write(OUT/'figure_provenance.csv',table)
    inputs=[]
    for p in sorted((paper/'evidence').rglob('*')):
        if not p.is_file():continue
        rel=p.relative_to(paper/'evidence')
        canonical=ROOT/'manifests'/rel
        if canonical.exists():
            inputs.append(dict(paper_evidence=str(rel),paper_hash=sha(p),repository_path=str(canonical.relative_to(ROOT)),
                               repository_hash=sha(canonical),identical=sha(p)==sha(canonical)))
    write(OUT/'checks/paper_evidence_comparison.csv',inputs)
    return table


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--paper',type=Path,required=True)
    a=parser.parse_args()
    print('Ledger',ledger(),'figures',len(figures(a.paper)))
