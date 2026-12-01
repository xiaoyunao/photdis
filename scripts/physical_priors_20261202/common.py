"""Bounded physical-prior experiment on the frozen unified Photdis sample."""
from pathlib import Path
import json
import numpy as np
from photdis_closeout_common import FROZEN, RESULT, read, sha, save_json, csv_rows, atomic_npz, verified_input
from photdis.stage1 import require_compute

ROOT = FROZEN.parent / "physical_priors_20261202"
ADVISOR = FROZEN.parent / "advisor_comparison_20261201"
OUT = ROOT/"tables"
GR = np.array([-np.inf,0,.5,.8,1.4,2,np.inf])
RZ = np.array([-np.inf,0,.3,.6,1.,np.inf])
# Three predeclared colour boxes (g-r bin, r-z bin).
BOXES = ((1,1),(2,2),(3,3))
R = np.array([-np.inf,16,18,20,21,22,23])
D = np.array([0,.5,1,2,3.333333333,5,10,20,np.inf])
MG = np.r_[-np.inf,np.arange(-10.,21.,.25),np.inf]


def doc(p):
    return json.loads(p.read_text())


def bin_id(values, edges):
    return np.searchsorted(edges[1:-1],values,side="right")


def subgroup(p, rows):
    return {k:v[rows] for k,v in p.items() if np.ndim(v)>0 and len(v)==len(p["ls_id"])}


def start():
    require_compute()
    OUT.mkdir(parents=True,exist_ok=True)
