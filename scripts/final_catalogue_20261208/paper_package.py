"""Assemble the author-facing evidence after the exact full-catalogue audit."""
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
from PIL import Image

from paper_figures import render


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()


def read_json(path):
    return json.loads(path.read_text())


def write_json(path,data):
    stage=path.with_suffix('.json.tmp')
    stage.write_text(json.dumps(data,indent=2,ensure_ascii=False,allow_nan=False)+'\n')
    stage.replace(path)


def source_table(destination,summary,repo):
    model=summary['model']
    tables=destination/'tables'
    old=repo/'manifests'
    close=old/'science_closeout_20261208'
    frozen=old/'three_results_20261203'
    sources=(
        ('Exact catalogue and route counts','complete.json','293,399,980 frozen PSF sources','exact full-catalogue count',tables/'complete.json'),
        ('Exact magnitude and hemisphere coverage','magnitude_counts.csv','293,399,980 frozen PSF sources','exact full-catalogue count',tables/'magnitude_counts.csv'),
        ('Exact shell mass and median counts','distance_layers.csv','all supported final-A PDFs','integrated PDF or hard separate counts',tables/'distance_layers.csv'),
        ('Fig01 observations and support','Fig01_information_domain.npz','full catalogue in the plot grid','exact cell count',destination/'figures/Fig01_information_domain.npz'),
        ('Fig01 reference and training','information_sources.json','85,693 reference-frame sources and original training members','original inverse probabilities',tables/'information_sources.json'),
        ('Fig02 fixed-field comparison','field_figure_inputs.npz','15,000 fixed-field sources','paired, weighted, display range in figure_ranges.json',frozen/'field_figure_inputs.npz'),
        ('Fig04 external cluster comparison','cluster_figure_inputs.npz','34,045 fixed members before figure cuts','common-age/distance cluster checks, range in figure_ranges.json',frozen/'cluster_figure_inputs.npz'),
        ('External distance accuracy','external_validation.csv','85,693 reference-frame sources','reference-frame weights, each channel own denominator',close/'external_validation.csv'),
        ('PDF shape and width','application_coverage.csv','275,757 sample frame','standardized estimate conditional on support',close/'application_coverage.csv'),
        ('Distance selection','distance_selection_response.csv','fixed spectroscopic reference frame','predictive PDF mass, with reference-distance errors',close/'distance_selection_response.csv'),
        ('P1 paired physics','physical_paired.csv','fixed field and clusters, paired common support','weighted scores and within-cluster/space-block intervals',close/'physical_paired.csv'),
        ('P2 four prior scenarios','prior_source_response.csv.gz','1,024 probability-sample sources','design-standardized weighted estimate',close/'prior_source_response.csv.gz'),
        ('P2 mechanism examples','prior_example_sources.json','two named LS_IDs','predeclared conditional selection, cached joint integrals',tables/'prior_example_sources.json'),
        ('FigA1 sky','FigA1_sky_footprint.npz','full catalogue','NESTED NSIDE=64 ICRS cells, frozen low-extinction area',destination/'figures/FigA1_sky_footprint.npz'),
        ('FigA2 distance seam','final_seam_pairs.npz','3,405 independent two-sided valid predictions','matched native observations, fixed roles',tables/'final_seam_pairs.npz'),
        ('Independent HSC photometry','hsc_sources.json','ELAIS-N1 and E-COSMOS native matched field samples','archived photometric measures and classification',tables/'hsc_sources.json'),
        ('Independent HSC held-out bands','heldout_bands.csv.gz','independent compact subsamples, i/y held out','frozen physical calibration and validation',old/'physical_priors_20261202/heldout_bands.csv.gz'),
        ('GD-1 appendix','gd1_appendix_windows.csv','262 known members','fixed sample and distance windows',close/'gd1_appendix_windows.csv'),
    )
    rows=[]
    for title,name,domain,method,path in sources:
        model_desc=';'.join(model.values())
        if title.startswith('P1'):
            model_desc+='; independent physical inputs anchored by '+sha(frozen/'likelihood.json')
        elif title.startswith(('P2','Independent HSC held')):
            model_desc='physical likelihood recipe SHA '+sha(frozen/'likelihood.json')
        elif title.startswith('Independent HSC photometry'):
            model_desc='Preserved native photometry and archived morphology'
        rows.append(dict(product=title,scientific_file=name,parent=domain,statistic=method,
                        model_binding=model_desc,input_sha256=sha(path)))
    pd.DataFrame(rows).to_csv(tables/'source_correspondence.csv',index=False)


def facts(destination,summary,root):
    tables=destination/'tables'
    frames=pd.read_csv(tables/'external_validation.csv')
    md=frames[frames.domain.isin(['r:18:20','r:20:21'])&frames.reference.isin(['gaia','specdis','spdist'])]
    md.to_csv(tables/'manuscript_external_accuracy.csv',index=False)
    ph=pd.read_csv(tables/'physical_paired.csv')
    ph[ph.reference.isin(['chosen','cluster'])].to_csv(tables/'manuscript_physical_pairs.csv',index=False)
    g=pd.read_csv(tables/'gd1_appendix_windows.csv')
    g[np.isneginf(g.phi_lo)&np.isposinf(g.phi_hi)&np.isclose(g.relative_window,.1)].to_csv(
        tables/'manuscript_gd1.csv',index=False)
    hold=pd.read_csv(tables/'heldout_bands.csv.gz')
    hold=hold[hold.domain.eq('compact')&hold.model.isin(['G','H'])]
    keep=['field','band','r_low','r_high','model','selected','valid','ess','residual_nMgy','center68','center95','log_score']
    hold[keep].to_csv(tables/'manuscript_hsc_holdout.csv',index=False)
    count={'observed_psf_sources':summary['sources'],'valid_distance_pdf':summary['pdfs'],
           'unsupported':summary['without_pdf'],'valid_fraction':summary['pdfs']/summary['sources'],
           'native_w1_eligible':summary['w1_eligible'],'w1_used':summary['w1_used'],
           'eligible_w1_unsupported':summary['routes']['w1_unsupported'],'area_deg2':23720.20,
           'n_sweeps':summary['n_partitions'],'catalogue_model_sha256':summary['model']}
    write_json(tables/'catalogue_facts.json',count)
    fields=[('Observed PSF sources',summary['sources']),('Sources with distance PDFs',summary['pdfs']),
            ('Sources without model support',summary['without_pdf']),
            ('Eligible 3.4-micron measurements',summary['w1_eligible']),
            ('PDFs using 3.4-micron colours',summary['w1_used']),
            ('Eligible 3.4-micron sources without a PDF',summary['routes']['w1_unsupported'])]
    layers=pd.read_csv(tables/'distance_layers.csv')
    with (tables/'catalogue_numbers.tex').open('w') as f:
        def row(*columns):
            print(' & '.join(columns),chr(92)*2,file=f)
        for name,value in fields:
            row(name,f'{value:,}')
        print('% Reference, observed r bin, N, robust relative scatter, severe tail',file=f)
        for z in md.itertuples():
            row(z.reference,z.domain[2:].replace(':','--'),f'{z.common:,}',
                f'{100*z.sigma_rel:.1f}'+chr(92)+'%',f'{100*z.tail:.1f}'+chr(92)+'%')
        print('% Distance interval, posterior probability mass, median-distance count',file=f)
        for z in layers.itertuples():
            hi=f'{z.distance_hi_kpc:g}' if np.isfinite(z.distance_hi_kpc) else '$'+chr(92)+'infty$'
            row(f'{z.distance_lo_kpc:g}--{hi}',f'{z.integrated_pdf_mass:,.1f}',f'{z.median_distance_count:,}')
    coverage=pd.read_csv(tables/'application_coverage.csv')
    original=coverage[(coverage.domain=='all')&(coverage.input=='all')].iloc[0]
    estimate=float(original.support_fraction)
    write_json(tables/'coverage_estimate_crosscheck.json',dict(
        exact_fraction=count['valid_fraction'],previous_standardized_fraction=estimate,
        ci95=[float(original.support_lo),float(original.support_hi)],
        difference_percentage_points=100*(count['valid_fraction']-estimate),
        exact_pdfs=summary['pdfs'],old_estimated_pdfs=float(original.standardized_pdf_count)))
    ids=[file.read_text().strip() for file in root.glob('*.jobid')]
    current=os.environ.get('SLURM_JOB_ID')
    if current and current.isdigit():
        ids.append(current)
    if ids:
        cmd=['sacct','-P','-j',','.join(sorted(set(ids))),'-o',
             'JobID,JobName,State,ExitCode,ElapsedRaw,AllocCPUS,ReqMem,CPUTimeRAW,TotalCPU,MaxRSS,MaxDiskRead,MaxDiskWrite,Start,End']
        (tables/'slurm_accounting.txt').write_text(subprocess.check_output(cmd,text=True))
    index=pd.read_csv(root/'reports/partition_index.csv')
    large=index.sort_values(['rows','partition'],ascending=[False,True]).head(16)
    large.to_csv(tables/'large_sweep_resources.csv',index=False)
    new=index[~index.reused_pilot]
    write_json(tables/'production_resource_totals.json',dict(
        reused_pilot_sources=int(index[index.reused_pilot].rows.sum()),
        inference_cpu_hours=float(new.predict_cpu_s.sum())/3600,
        inference_shard_wall_hours=float(new.predict_wall_s.sum())/3600,
        export_shard_wall_hours=float(index.export_wall_s.sum())/3600,input_lustre_read_bytes=int(index.predict_read_bytes.sum()),
        pdf_bytes=summary['pdf_bytes'],fits_bytes=summary['fits_bytes'],
        multiplier=1e6/summary['sources'],benchmark_cpu_hours=2577,benchmark_logical_core_hours=4190))
    with (tables/'catalogue_facts.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(('quantity','value'))
        writer.writerows((k,v) for k,v in count.items() if k!='catalogue_model_sha256')


def validate(destination):
    found=sorted((destination/'figures').glob('*.pdf'))
    assert len(found)==9
    details={}
    for pdf in found:
        p=pdf.with_suffix('.png')
        assert pdf.read_bytes().startswith(b'%PDF-')
        with Image.open(p) as im:
            np.testing.assert_allclose(im.info['dpi'],[300,300],atol=.2)
            details[pdf.name]=dict(size=im.size,sha256=sha(pdf))
    return details


def main():
    root,repo,inputs=map(Path,sys.argv[1:4])
    summary=read_json(root/'reports/complete.json')
    assert summary['sources']==293399980 and summary['n_partitions']==1730
    assert sha(root/'reports/partition_index.csv')==summary['partition_index_sha256']
    assert sha(root/'reports/catalogue_sky.npz')==summary['sky_sha256']
    dest=render(root,repo,inputs)
    facts(dest,summary,root)
    source_table(dest,summary,repo)
    for name in ('README.md','captions.md','quickstart.py'):
        shutil_path=repo/'docs/final_catalogue_20261208'/name
        if shutil_path.is_file():
            (dest/name).write_bytes(shutil_path.read_bytes())
    (dest/'tables/partition_index.csv').write_bytes((root/'reports/partition_index.csv').read_bytes())
    figures=validate(dest)
    files={str(p.relative_to(dest)):sha(p) for p in sorted(dest.rglob('*')) if p.is_file() and p.name!='READY.json'}
    write_json(dest/'READY.json',dict(catalogue_summary_sha=sha(root/'reports/complete.json'),
                   catalogue_root=str(root),files=files,figures=figures,summary=summary))
    print(f'Final catalogue and paper package closed at {root}',flush=True)


if __name__=='__main__':
    main()
