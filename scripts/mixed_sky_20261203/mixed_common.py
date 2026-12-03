"""Paths, protocol and identities shared by the post-d7125fb comparison."""
import json
from pathlib import Path
import numpy as np
from project_tiles import OUT as GAIA,S,PHY,require_compute,atomic_npz,save_json,sha
from photdis_closeout_common import read
from models import digest
from photdis_advisor_roster import take
ROOT=GAIA.parent/'mixed_sky_20261203'
TAB=ROOT/'tables'
PROTOCOL=Path(__file__).with_name('protocol.json')
BASES=['Mix-C10','Mix-CM10']
SKY=['Gaia-CM10-Omega','Mix-CM10-Omega']
OLD=['production_C','CM','Gaia-C10','Gaia-CM10']
def omega(l,b):
    l,b=np.broadcast_arrays(np.asarray(l,float),np.asarray(b,float))
    lon=np.deg2rad(l%360);lat=np.deg2rad(b)
    c=np.where(abs(b)==90.,0.,np.cos(lat))
    return np.column_stack((c*np.cos(lon),c*np.sin(lon),np.sin(lat)))
def roster(role):
    return read((ROOT if role=='GD-1' else GAIA)/'rosters'/f'{role}.npz')
def rolelist():
    roles=['development_fields','development_clusters','fixed_review_fields','fixed_review_clusters','faint','E-COSMOS','ELAIS-N1']
    assert set(roles)==set(json.loads((GAIA/'freeze.json').read_text())['roles'])
    return roles+['GD-1']
