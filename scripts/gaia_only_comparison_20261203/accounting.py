"""Summarise Slurm parents once; retain per-step evidence in scratch."""
import csv
from collections import Counter, defaultdict
from pathlib import Path
import json
import os
import re
from statistics import median


def seconds(value):
    if not value or value=='Unknown':
        return 0.
    days,sep,hms=value.partition('-')
    if not sep:
        days,hms=0,days
    total=0.
    for field in hms.split(':'):
        total=60*total+float(field)
    return 86400*int(days)+total


def family(row):
    work=row['WorkDir'].lower()
    job=row['JobName']
    if 'legacy-satellite-search' in work:
        return 'legacy-satellite-search'
    if 'photdis' in work or 'photdis' in job.lower():
        return 'Photdis'
    if job=='interactive':
        return 'interactive, attribution unspecified'
    return 'other projects or unassigned'


def run():
    root=Path(os.environ['PHOTDIS_DATA_ROOT'])/'gaia_only_comparison_20261203'
    raw=root/'accounting/accounting.psv'
    with raw.open() as f:
        data=list(csv.DictReader(f,delimiter='|'))
    groups=defaultdict(list)
    for r in data:
        if '.' not in r['JobID'] and int(r['CPUTimeRAW'] or 0)>0:
            groups[family(r)].append(r)
            if re.match(r'ls.*-south_',r['JobName']):
                groups['mail_south'].append(r)
                if '_extension' in r['JobName']:
                    groups['mail_south_extension'].append(r)
            if 'photdis-unified-bundle' in r['JobName'] or r['JobName']=='interactive':
                groups['name_'+r['JobName']].append(r)
    rows=[]
    for name,group in sorted(groups.items()):
        alloc=sum(int(x['CPUTimeRAW']) for x in group)
        used=sum(seconds(x['TotalCPU']) for x in group)
        rows.append(dict(group=name,jobs=len(group),states=dict(Counter(x['State'].split()[0] for x in group)),
                         allocated_logical_cpu_h=alloc/3600,used_cpu_h=used/3600,efficiency=used/alloc,
                         physical_node_elapsed_h=sum(int(x['NNodes'] or 0)*int(x['ElapsedRaw']) for x in group)/3600))
    examples=[]
    with (root/'accounting/examples.psv').open() as f:
        refs=list(csv.DictReader(f,delimiter='|'))
    for r in refs:
        if '.' in r['JobID']:
            continue
        steps=[s for s in refs if re.fullmatch(re.escape(r['JobID'])+r'\.\d+',s['JobID'])]
        examples.append(dict(job=r['JobID'],name=r['JobName'],workdir_project=family(r),allocated_cpus=int(r['AllocCPUS']),
            requested_memory=r['ReqMem'],elapsed_s=int(r['ElapsedRaw']),step_count=len(steps),
            step_cpu_median_s=median(seconds(s['TotalCPU']) for s in steps) if steps else None,
            task_peak_RSS_MiB=[float(s['MaxRSS'].removesuffix('M')) for s in steps if s['MaxRSS'].endswith('M')]))
    result=dict(parent_summary=rows,examples=examples,source_rows=len(data),source='accounting/accounting.psv',
          unit='CPUTimeRAW / 3600 logical CPU h; TotalCPU / 3600 measured CPU h; node elapsed excludes no shared fractions',
          groups='mail_* and name_* overlap project groups; never sum the two classifications')
    (root/'historical_usage.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':
    run()
