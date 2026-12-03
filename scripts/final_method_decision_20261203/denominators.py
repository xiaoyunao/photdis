"""Export reference-, layer- and pair-specific risk sets with source and weight digests."""
import json
import numpy as np
import pandas as pd
from mixed_common import require_compute,roster,read,digest,atomic_npz
from photdis_advisor_statistics import chosen_refs,phase_group,MU_LAYER,PROTOCOL
from photdis_cached_production import production_support
from photdis_advisor_models import receipt_read
from field_final import OUT,TAB,C,AD,NAMES
from photdis_closeout_common import ess
def run():
    require_compute();rows=[];info=json.loads((AD/'roster/roster_receipt.json').read_text())
    for role in ['development_fields','fixed_review_fields']:
        for cohort in ['historical','current']:
            p=roster(role) if cohort=='current' else receipt_read(AD,role)[0];s={};n=len(p['ls_id'])
            if cohort=='current':
                for name in NAMES+['W-C1']:
                    a=pd.read_csv(TAB/f'{role}_{name}_plot.csv.gz')
                    np.testing.assert_array_equal(a.ls_id,p['ls_id']);s[name]=a.supported.to_numpy(bool)
            else:
                s[C]=production_support(role,p,info)
                for name in ['CM','W-C1']:
                    a=read(AD/'predictions'/role/(name+'.npz'),['ls_id','supported']);np.testing.assert_array_equal(a['ls_id'],p['ls_id']);s[name]=a['supported']
                s['R_prod']=s[C]|(p['q12']&s['W-C1']&(p['common_observed_r']<21))
            refs=chosen_refs(p,info['reference_offsets']);w=p['weight']
            pairs=[(k,C) for k in s if k!=C]+[(k,'CM') for k in ['W-C1','R_prod','Mix-CM10'] if k in s]
            group=phase_group(p);temp=np.where(np.isfinite(p['specdis_teff']),p['specdis_teff'],p['spdist_teff']);lo,hi=PROTOCOL['spectroscopic_K_giant_teff_K']
            ids={k:p[k] for k in ['ls_id','sky_block','weight']}
            for a,b in pairs:
                common=s[a]&s[b];ids[a+'__'+b]=np.flatnonzero(common)
                for ch,v in refs.items():
                    available=np.isfinite(v[:,0]);bin_id=np.digitize(v[:,0],MU_LAYER)
                    groups={'all':np.ones(n,bool),'ordinary_dwarf':group==0,'metal_poor_dwarf':group==1,
                         'giant_5_10':(group==3)&(bin_id==2)&available,'K_giant':(group==3)&(temp>=lo)&(temp<=hi),
                         'faint_20_21':p['common_observed_r']>=20,'north':p['north'],'south':~p['north']}
                    for tag,g in groups.items():
                        ix=g&common&available
                        rows.append(dict(cohort=cohort,role=role,candidate=a,base=b,reference=ch,domain=tag,
                            parent_n=g.sum(),candidate_supported=(g&s[a]).sum(),base_supported=(g&s[b]).sum(),
                            n_common=(g&common).sum(),n_ref=(g&available).sum(),n_scored=ix.sum(),ess=ess(w[ix]),blocks=len(np.unique(p['sky_block'][ix])),ids=digest(p['ls_id'][ix]),weight_hash=digest(w[ix])))
            atomic_npz(OUT/f'{cohort}_{role}_pair_rosters.npz',**ids)
    pd.DataFrame(rows).to_csv(TAB/'roster_and_support.csv',index=False)
if __name__=='__main__':run()
