"""Reduce one sacct export and per-command time logs using the previous audit conventions."""
import argparse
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
if __name__=='__main__':main()
