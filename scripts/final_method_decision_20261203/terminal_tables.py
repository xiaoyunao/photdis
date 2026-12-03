"""Join historical and current evidence while retaining the identity of each risk set."""
from pathlib import Path
import json
import sys
import numpy as np
import pandas as pd
from plates import TAB,ROOT,METHODS,C,SYSTEMS,ident
M=ROOT/'manifests';HIST=M/'advisor_production_comparison_20261201';MIX=M/'mixed_sky_20261203';GAIA=M/'gaia_only_comparison_20261203'
def field():
    cases=[];decisions=[];cells=[]
    def add(role,cohort,source,d,g):
        d=d.copy();d['role']=role;d['cohort']=cohort;d['source']=source;cases.append(d)
        for item in g:
            t=d[d.selection==item['selection']]
            for (a,b),x in t.groupby(['candidate','base']):
                if 'candidate' in item and (item['candidate']!=a or item.get('base')!=b):continue
                chosen=x[x.reference=='chosen'].set_index('domain')
                if 'all' not in chosen.index:continue
                rec=dict(role=role,cohort=cohort,source=source,selection=item['selection'],candidate=a,base=b,n=int(chosen.at['all','common_n']),ess=chosen.at['all','ess'],**{k:item.get(k) for k in ['global_cells','global_gain','global_low95','global_high95','global_blocks','global_delete_min','global_undefined_deletion']})
                rec['gate']=item.get('gate',item.get('gate_status','pass' if item.get('passed') else 'fail'))
                for s in ['ordinary_dwarf','faint_20_21']:
                    for col in ['common_n','base_tail','candidate_tail','tail_change_high95','abs_bias_worsening']:
                        rec[s+'_'+col]=chosen.at[s,col] if s in chosen.index else np.nan
                decisions.append(rec)
    old=pd.concat([pd.read_csv(HIST/f) for f in ['direct_comparisons.csv','routing_comparisons.csv']])
    gs=pd.read_csv(HIST/'global_scores.csv')
    for role in ['development_fields','fixed_review_fields']:
        keys=['direct_CM','route_production','direct_W1','Q12_five']
        d=old[(old.role==role)&old.selection.isin(keys)]
        add(role,'historical','adopted December 1 scores',d,gs[(gs.role==role)&gs.selection.isin(keys)].to_dict('records'))
        for stage,dir,which in [('final',TAB,None),('factor',MIX,['Mix-CM10__production_C','Mix-CM10__CM','Mix-C10__production_C','Mix-CM10__Mix-C10','Mix-CM10__Gaia-CM10','Mix-C10__Gaia-C10','Mix-CM10__G','Mix-CM10__H']),('auxiliary',MIX,['Mix-CM10-Omega__production_C']),('sky',MIX,['Mix-CM10-Omega__Mix-CM10','Gaia-CM10-Omega__Gaia-CM10']),('cache',MIX,['four_CM__production_C','Gaia-C10__production_C','W1_route__production_C'])]:
            base=dir/f'{stage}_{role}'
            data=pd.read_csv(str(base)+'_statistics.csv.gz');g=json.loads(Path(str(base)+'_decision.json').read_text())
            v=pd.read_csv(str(base)+'_cells.csv.gz');v=v[v.global_cell]
            if which is not None:
                data=data[data.selection.isin(which)];g=[x for x in g if x['selection'] in which];v=v[v.selection.isin(which)]
            add(role,'current',stage,data,g);cells.append(v.assign(role=role,stage=stage,cohort='current'))
        gaia=pd.read_csv(GAIA/'paired_field_statistics.csv')
        gs2=json.loads((GAIA/'decision.json').read_text())['fields'][role]
        sel='Gaia-CM10__production_C'
        add(role,'current','Gaia-only comparison',gaia[(gaia.role==role)&(gaia.selection==sel)],[g for g in gs2 if g['selection']==sel])
    all_rows=pd.concat(cases,ignore_index=True)
    all_rows.to_csv(TAB/'field_pairwise_statistics.csv.gz',index=False)
    pd.DataFrame(decisions).to_csv(TAB/'adoption_decisions.csv',index=False)
    hc=pd.read_csv(HIST/'global_cells.csv');cells.append(hc[hc.global_cell&hc.selection.isin(keys)].assign(cohort='historical',stage='December 1'))
    pd.concat(cells,ignore_index=True).to_csv(TAB/'eligible_scoring_cells.csv.gz',index=False)
    # Plot summaries also cover the production-only and complete model intersections.
    p=pd.read_csv(TAB/'fixed_review_fields_plot_roster.csv.gz').set_index('ls_id')
    arms={n:pd.read_csv(TAB/f'fixed_review_fields_{n}_plot.csv.gz').set_index('ls_id') for n in METHODS}
    common=np.logical_and.reduce([ar.supported for ar in arms.values()])
    results=[]
    from photdis_final_v2_figures import wq,ess
    for name in METHODS+['all_common']:
        arm='CM' if name=='all_common' else name
        support=common if name=='all_common' else arms[arm].supported&arms[C].supported
        for ref in ['gaia','specdis','spdist','chosen']:
            ext=p[ref+'_ref'];ok=support&ext.notna();w=p.weight[ok].to_numpy()
            for which in set([arm,C]):
                z=arms[which].loc[ok];err=z.mu50.to_numpy()-ext[ok].to_numpy();rel=10**(err/5)-1
                results.append(dict(page=name,model=which,reference=ref,parent=len(p),n=ok.sum(),support=arms[which].supported.sum(),fraction=arms[which].supported.mean(),ess=ess(w),blocks=p.sky_block[ok].nunique(),ids=ident(z.index),bias=wq([.5],err,w)[0],sigma_rel=1.4826*wq([.5],abs(rel-wq([.5],rel,w)[0]),w)[0],tail=np.average(abs(err)>1,weights=w),mean_logscore=np.average(z['score_'+ref],weights=w),window=np.average(z['window_'+ref],weights=w)))
    pd.DataFrame(results).to_csv(TAB/'field_plate_statistics.csv',index=False)
def cluster():
    p=pd.read_csv(TAB/'cluster_roster.csv.gz').set_index('ls_id')
    phase=pd.read_csv(TAB/'cluster_cmd_groups.csv.gz').set_index('ls_id')
    np.testing.assert_array_equal(np.sort(p.index),np.sort(phase.index));p['cmd_group']=phase.cmd_group
    arms={name:pd.read_csv(TAB/f'cluster_{name}_plot.csv.gz').set_index('ls_id') for name in METHODS+['K']}
    out=[];flow=[]
    old=pd.read_csv(M/'scientific_closeout_20261129/systems/cluster_membership_recovery.csv').set_index('system')
    for name,z in arms.items():
        for system in SYSTEMS:
            pp=p[p.system==system];span=pp.common_observed_r.between(20,21,inclusive='left')
            masks={'all':np.ones(len(pp),bool),'published_lower_MS':span&(pp.phase=='lower_MS'),'20-21':span,
                   'cap_20-21':span&pp.old_review,'cap_lower_MS':span&pp.old_review&(pp.phase=='lower_MS'),
                   'bright_lt18':pp.common_observed_r<18,'18-20':pp.common_observed_r.between(18,20,inclusive='left'),
                   'r_ge21':pp.common_observed_r>=21,'original_w1_switch':pp.switched}
            masks.update({g:pp.cmd_group==g for g in phase.cmd_group.unique()})
            for label,mask in masks.items():
                parent=pp[mask];ix=parent.index.intersection(z.index);both=ix.intersection(arms[C].index)
                flow.append(dict(model=name,system=system,domain=label,published_members=old.at[system,'qualified_p_gt_0p9'],in_S=old.at[system,'external_S'],role=len(pp),parent=len(parent),base_supported=parent.index.isin(arms[C].index).sum(),candidate_supported=len(ix),common=len(both),cap_in_parent=parent.old_review.sum(),ids=ident(both),candidate_ids=ident(ix),scale_sigma=pp.scale_common_sigma.iloc[0]))
                if not len(both):continue
                ref=pp.loc[both,'mu'].to_numpy();err=z.loc[both,'mu50'].to_numpy()-ref;sigma=pp.scale_common_sigma.iloc[0]
                baseline=arms[C].loc[both,'mu50'].to_numpy()-ref;rng=np.random.default_rng(20261203)
                med=[];paired=[];share=[]
                for _ in range(24):
                    ii=rng.integers(0,len(both),(16,len(both)));shift=rng.normal(0,sigma,16)
                    a=np.median(err[ii],axis=1);b=np.median(baseline[ii],axis=1);med.extend(a);share.extend(a-shift);paired.extend(abs(b-shift)-abs(a-shift))
                selected=z.loc[both];ratio=10**(err/5)-1
                rec=dict(model=name,system=system,domain=label,parent=len(parent),supported=len(ix),common=len(both),ids=ident(both),median_bias=np.median(err),distance_fraction=np.median(ratio),sigma_rel=1.4826*np.median(abs(ratio-np.median(ratio))),tail=np.mean(abs(err)>1),window=selected.window.mean(),near=selected.near.mean(),logscore=selected.score.mean(),median_hit=np.mean(abs(err)<=.5),width68=(selected.mu84-selected.mu16).median(),width95=(selected.mu975-selected.mu025).median(),center68=np.mean((selected.mu16<=ref)&(ref<=selected.mu84)),center95=np.mean((selected.mu025<=ref)&(ref<=selected.mu975)),baseline_bias=np.median(baseline),baseline_window=arms[C].loc[both,'window'].mean(),baseline_near=arms[C].loc[both,'near'].mean(),baseline_logscore=arms[C].loc[both,'score'].mean(),scale_sigma=sigma)
                for tag,v in [('fixed_scale_bias',med),('shared_scale_bias',share),('paired_abs_bias_improvement',paired)]:
                    rec[tag+'_lo95'],rec[tag+'_hi95']=np.quantile(v,[.025,.975])
                out.append(rec)
    d=pd.DataFrame(out);d.to_csv(TAB/'cluster_pairwise_statistics.csv',index=False)
    f=pd.DataFrame(flow);f.to_csv(TAB/'cluster_membership_map.csv',index=False)
    reference={'NGC_6362':(1451,.586),'M13':(5246,1.048),'M30':(1102,.923),'M92':(2137,1.073)}
    for s,(n,b) in reference.items():
        row=d[(d.model==C)&(d.system==s)&(d.domain=='published_lower_MS')].iloc[0]
        assert row.common==n and abs(row.median_bias-b)<.001,(s,row.common,row.median_bias)
if __name__=='__main__':
    for tag in sys.argv[1:] or ['field','cluster']:(field if tag=='field' else cluster)()
