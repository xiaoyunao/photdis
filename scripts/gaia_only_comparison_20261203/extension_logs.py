"""Classify failed satellite-search array elements from their existing step logs."""
import csv
from collections import Counter
from pathlib import Path
import os
import re
import json


def run():
    root=Path(os.environ['PHOTDIS_DATA_ROOT'])/'gaia_only_comparison_20261203'
    with (root/'accounting/accounting.psv').open() as f:data=list(csv.DictReader(f,delimiter='|'))
    counts=Counter();rows=[]
    for r in data:
        # sacct's raw SubmitLine includes embedded newlines from multiline submission commands.
        if not re.fullmatch(r'\d+(?:_\d+)?',r.get('JobID') or ''):
            continue
        name=r.get('JobName') or ''
        if 'legacy-satellite-search' not in (r.get('WorkDir') or '') or not re.match(r'ls.*-south_.*_extension',name):
            continue
        state,raw=r['State'].split()[0],r['JobIDRaw']
        if state=='COMPLETED':continue
        work=Path(r['WorkDir'])
        region='regional_'+name.replace('ls','v',1).replace('-','_')
        logs=sorted((work/region/'logs').glob('*-'+raw+'.log'))
        causes=set()
        if state in ('TIMEOUT','OUT_OF_MEMORY'):causes.add(state)
        for p in logs:
            with p.open('rb') as f:
                f.seek(max(0,p.stat().st_size-65536));txt=f.read().decode(errors='replace')
            for pat,label in [('Disk quota exceeded','disk_quota'),('No space left on device','filesystem_full'),
                              ('MemoryError|Out Of Memory|oom_kill','OUT_OF_MEMORY'),('DUE TO TIME LIMIT','TIMEOUT'),
                              ('Connection timed out|ReadTimeout','external_timeout'),('No such file or directory','missing_file')]:
                if re.search(pat,txt,re.I):causes.add(label)
        reason='+'.join(sorted(causes)) if causes else 'unresolved'
        counts[reason]+=1
        rows.append(dict(job=r['JobID'],name=name,state=state,step_logs=len(logs),cause=reason))
    if len(rows)!=32 or len({row['job'] for row in rows})!=32:
        raise ValueError(f'Unexpected number of unique failed array elements: {len(rows)}')
    (root/'extension_failure_causes.json').write_text(json.dumps(dict(counts=dict(counts),parents=rows),indent=2)+'\n')


if __name__=='__main__':run()
