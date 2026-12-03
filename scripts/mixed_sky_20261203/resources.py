"""Reduce one sacct export and per-command time logs using the previous audit conventions."""
import argparse
import csv
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'gaia_only_comparison_20261203'))
import resource_usage
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('sacct',type=Path);ap.add_argument('logs',type=Path);ap.add_argument('output',type=Path)
    args=ap.parse_args()
    resource_usage.summarize(args.sacct,args.output,workdir='/pscratch/sd/y/yunao/photdis_mixed_sky_20261203_code')
    resource_usage.timing_logs(args.logs,args.output)
    for name in ('resource_usage.csv', 'execution_stages.csv'):
        path = args.output / name
        path.write_bytes(path.read_bytes().replace(b'\r\n', b'\n'))
    with (args.output/'resource_usage.csv').open() as stream:
        parents={row['job_id'] for row in csv.DictReader(stream)}
    with args.sacct.open() as stream:
        steps=[row for row in csv.DictReader(stream,delimiter='|') if '.' in row['JobID'] and row['JobID'].split('.')[0] in parents]
    columns=['JobID','State','ExitCode','ElapsedRaw','AllocCPUS','CPUTimeRAW','TotalCPU','MaxRSS','MaxDiskRead','MaxDiskWrite']
    with (args.output/'resource_steps.csv').open('w') as stream:
        writer=csv.DictWriter(stream,columns,extrasaction='ignore',lineterminator='\n')
        writer.writeheader();writer.writerows(steps)
if __name__=='__main__':main()
