"""Measure sky extrapolation separately from support and test longitude continuity."""
import joblib
import pandas as pd
import numpy as np
from scipy.spatial import cKDTree
from photdis_closeout_common import ess,quantile
from photdis.baseline_v1 import support
from mixed_common import *
from model_job import model_path
from evaluation import AD
from photdis.stage1 import hash_ids

def distances(tree,xyz,k):
    chords=tree.query(xyz,k=k)[0][:,-1]
    return np.rad2deg(2*np.arcsin(np.clip(chords/2,0,1)))
def run():
    require_compute()
    coverage=[];seams=[];skyrows=[];branch=[];blocks=[]
    prior=pd.read_csv(GAIA/'tables/sky_coverage.csv.gz').groupby(['sky_block','pool']).n.sum().unstack(fill_value=0)
    g=read(GAIA/'rosters/training.npz',['ls_id','l','b'])
    mix=read(ROOT/'rosters/training.npz',['ls_id','l','b','sky_block','label_Mg','label_source','common_mag0'])
    for label in SKY:
        train=g if label==SKY[0] else mix
        vec=omega(train['l'],train['b']);tree=cKDTree(vec);rank=hash_ids(train['ls_id'].astype('u8'))
        sample=np.argpartition(rank,32768)[:32768];angle99=np.quantile(distances(tree,vec[sample],11),.99)
        model=joblib.load(model_path(label),mmap_mode='r')
        for role in rolelist():
            p=roster(role);vec2=omega(p['l'],p['b'])
            angle=distances(tree,vec2,10);neighbour=angle<=angle99
            path=ROOT/'predictions'/role/f'{label}.npz';ok=read(path,['supported'])['supported'];w=p['weight']
            atomic_npz(ROOT/f'sky_{label}_{role}.npz',ls_id=p['ls_id'],photo_supported=ok,angle10_deg=angle,sky_near=neighbour)
            for tag,idx in [('all',np.ones(len(w),bool)),('photometric',ok)]:
                row=dict(model=label,role=role,domain=tag,n=idx.sum(),angular_99_train_deg=angle99)
                if idx.any():row.update(weighted_sky_near=np.average(neighbour[idx],weights=w[idx]),angle50_deg=quantile(angle[idx],w[idx],[.5])[0],angle95_deg=quantile(angle[idx],w[idx],[.95])[0])
                skyrows.append(row)
            if role.endswith('fields'):
                for sk in np.unique(p['sky_block']):
                    s=p['sky_block']==sk;ww=w[s];inv=p['flux_ivar'][s].astype(float)
                    bandlimits=22.5-2.5*np.log10(5/np.sqrt(inv))
                    rec=dict(model=label,role=role,block=sk,median_angle10_deg=quantile(angle[s],ww,[.5])[0],depth_r_5sigma=quantile(bandlimits[:,1],ww,[.5])[0],n=s.sum(),ess=ess(ww))
                    if sk in prior.index:
                        vals=prior.loc[sk]
                        rec.update({f'parent_rate_{k}':float(vals[k]/vals['parent']) for k in vals.index if vals['parent'] and k not in ('parent',)})
                    blocks.append(rec)
            if role!='fixed_review_fields':continue
            idx=np.flatnonzero(ok)
            if not len(idx):continue
            idx=idx[np.linspace(0,len(idx)-1,min(256,len(idx))).astype(int)]
            m=p['common_mag0'][idx];b=p['b'][idx].astype(float);l=p['l'][idx].astype(float)
            def prob(lon):
                return model.distribution(model.feature_matrix(np.c_[m,omega(lon,b)]))[0]
            diff=abs(prob(l)-prob(l+360)).max();assert diff<2e-6
            for center in [0.,45.,90.,135.,180.,225.,270.,315.]:
                for offset in [.01,.1,.5]:
                    a=prob(np.full(len(idx),center-offset));bb=prob(np.full(len(idx),center+offset))
                    tv=.5*np.abs(bb-a).sum(1)
                    seams.append(dict(model=label,longitude=center,offset_deg=offset,n=len(tv),tv_median=np.median(tv),tv_mean=tv.mean(),tv95=np.quantile(tv,.95),tv_max=tv.max(),periodic_max_bin=diff))
    targets=pd.read_csv(TAB/'mechanism_targets.csv');q=targets[['g0','r0','z0']].to_numpy()
    for name in BASES:
        model=joblib.load(model_path(name),mmap_mode='r')
        d,ix=model.nn.kneighbors((model.feature_matrix(q)-model.mean)/model.scale,n_neighbors=64)
        for i,nn in enumerate(ix):
            for label,sel in [('all',np.ones(len(nn),bool)),('Gaia',mix['label_source'][nn]==0),('SpecDis',mix['label_source'][nn]==1),('SPDist',mix['label_source'][nn]==2)]:
                y=mix['label_Mg'][nn][sel]
                branch.append(dict(target=targets.ls_id[i],category=targets.category[i],model=name,channel=label,n=len(y),n_Mg_4_8=((y>=4)&(y<8)).sum(),n_Mg_ge10=(y>=10).sum(),median_Mg=np.median(y) if len(y) else None))
    a=read(AD/'roster/coverage.npz',['TYPE','common_observed_r','north','common_mag0','coverage_weight']);b=roster('faint')
    assert (a['TYPE']==b'PSF').all() and (b['TYPE']==b'PSF').all()
    mags=np.r_[a['common_mag0'],b['common_mag0']];r=np.r_[a['common_observed_r'],b['common_observed_r']];north=np.r_[a['north'],b['north']];w=np.r_[a['coverage_weight'],b['weight']]
    cmd=pd.read_csv(GAIA/'tables/cmd_coverage.csv.gz');cmd=cmd[cmd.layer=='cmd_parent'];exact=0
    for name in BASES:
        model=joblib.load(model_path(name),mmap_mode='r')
        ok=np.concatenate([support(model,m) for m in np.array_split(mags,64)])
        for side,s in [('north',north),('south',~north)]:
            for low,high in zip([-np.inf,16,18,20,21,22],[16,18,20,21,22,23]):
                sel=s&(r>=low)&(r<high);n=cmd[(cmd.side==side)&(cmd.r_low>=low)&(cmd.r_low<high)].n.sum()
                coverage.append(dict(model=name,hemisphere=side,low=low,high=high,parent=n,n=sel.sum(),qualified=(sel&ok).sum(),weighted_fraction=np.average(ok[sel],weights=w[sel]),ess=ess(w[sel])))
        assert sum(q['parent'] for q in coverage if q['model']==name)==293399980
    for name,rows in [('direction_support',skyrows),('direction_seam',seams),('block_environment',blocks),('matched_branch_supply',branch),('mixed_footprint',coverage)]:
        pd.DataFrame(rows).to_csv(TAB/(name+'.csv.gz'),index=False)
if __name__=='__main__':run()
