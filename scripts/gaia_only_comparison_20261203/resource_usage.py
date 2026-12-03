"""Report this experiment's completed allocations, using each Slurm parent exactly once."""
import argparse
import csv
import json
import re
from pathlib import Path

from accounting import seconds

WORKDIR = '/pscratch/sd/y/yunao/photdis_gaia_20261203_code'


def mib(text):
    if not text:
        return None
    units = {'K': 1/1024, 'M': 1, 'G': 1024, 'T': 1024**2}
    unit = text[-1]
    return float(text[:-1]) * units[unit] if unit in units else float(text) / 1024**2


def summarize(src, output, *, workdir=WORKDIR):
    with src.open() as stream:
        rows = list(csv.DictReader(stream, delimiter='|'))
    jobs = []
    for row in rows:
        job = row['JobID']
        if '.' in job or row['WorkDir'].rstrip('/') != workdir:
            continue
        steps = [s for s in rows if s['JobID'].startswith(job + '.')]
        rss = [mib(s['MaxRSS']) for s in steps if s['MaxRSS']]
        disk = {}
        for column in ('MaxDiskRead','MaxDiskWrite'):
            vals = [mib(s[column]) for s in steps if s.get(column)]
            disk['max_step_task_'+column+'_MiB'] = max(vals) if vals else None
        used = seconds(row['TotalCPU'])
        alloc = int(row['CPUTimeRAW'] or 0)
        status = row['State'].split()[0]
        jobs.append(dict(job_id=job, name=row['JobName'], state=status, exit_code=row['ExitCode'],
                    start_pacific=row['Start'],end_pacific=row['End'],elapsed_s=int(row['ElapsedRaw']), requested_wall_min=int(row['TimelimitRaw']),
                    logical_cpus=int(row['AllocCPUS'] or 0), req_mem=row['ReqMem'],
                    allocated_logical_cpu_h=alloc/3600, full_node_equivalent_h=alloc/(3600*256),
                    measured_cpu_h=used/3600, efficiency=used/alloc if alloc else None,
                    largest_task_MaxRSS_MiB=max(rss) if rss else None,
                    nonzero_exit_parent=status not in ('COMPLETED','RUNNING','PENDING','COMPLETING') and alloc>0,**disk))
    if not jobs:
        raise ValueError('No allocations found for the experiment')
    output.mkdir(parents=True,exist_ok=True)
    with (output/'resource_usage.csv').open('w') as stream:
        writer = csv.DictWriter(stream,jobs[0].keys())
        writer.writeheader()
        writer.writerows(jobs)
    alloc = sum(r['allocated_logical_cpu_h'] for r in jobs)
    used = sum(r['measured_cpu_h'] for r in jobs)
    summary = dict(source='sacct parents; largest single-task MaxRSS from steps',jobs=len(jobs),
                   allocated_logical_cpu_h=alloc, measured_cpu_h=used, efficiency=used/alloc if alloc else None,
                   full_node_equivalent_h=alloc/256, failed_parent_allocated_logical_cpu_h=sum(r['allocated_logical_cpu_h'] for r in jobs if r['nonzero_exit_parent']),
                   zero_cost_cancellations=sum(r['state']=='CANCELLED' and not r['elapsed_s'] for r in jobs),
                   unfinished=[r['job_id'] for r in jobs if r['state'] in ('RUNNING','PENDING','COMPLETING')])
    (output/'resource_usage.json').write_text(json.dumps(summary,indent=2)+'\n')

def timing_logs(directory, output):
    records=[]
    for path in sorted(directory.glob('*.log')):
        blocks=re.split(r'Command being timed: "([^"]+)"',path.read_text(errors='replace'))
        for cmd,body in zip(blocks[1::2],blocks[2::2]):
            def val(label):
                found=re.search(r'^\s*'+re.escape(label)+r': (.+)$',body,re.MULTILINE)
                return found.group(1).strip() if found else None
            jid=re.search(r'-(\d{8})(?:[-.]|$)',path.name)
            records.append(dict(job=jid.group(1) if jid else None,log=path.name,command=cmd,
                elapsed_s=seconds(val('Elapsed (wall clock) time (h:mm:ss or m:ss)')),
                measured_cpu_s=float(val('User time (seconds)'))+float(val('System time (seconds)')),
                peak_process_rss_KiB=val('Maximum resident set size (kbytes)'),input_blocks=val('File system inputs'),
                output_blocks=val('File system outputs'),exit=val('Exit status')))
    if records:
        with (output/'execution_stages.csv').open('w') as f:
            w=csv.DictWriter(f,records[0].keys());w.writeheader();w.writerows(records)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('input',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--logs',type=Path)
    args=parser.parse_args()
    summarize(args.input,args.output)
    if args.logs:timing_logs(args.logs,args.output)
