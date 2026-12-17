"""Resumable THPACK9 tuning and benchmark; Python standard library only."""
import argparse, csv, hashlib, json, math, os, platform, statistics as st, sys, time, traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from packing3d_tuned import load_thpack9, decode, default_order, validate, pack_to_rows
from group_solver_tuned import solve, COUNTERS, OPERATORS
from report_graphs import tuning_figures, final_figures, confirmation_figure, holdout_figure, figure_index
ROOT=Path(__file__).resolve().parent
INST={}; BASES={}

def atomic(path,obj):
    path.parent.mkdir(parents=True,exist_ok=True);tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(obj,indent=2,allow_nan=False),encoding='utf8');os.replace(tmp,path)

def read(path): return json.loads(path.read_text(encoding='utf8'))
def table(path,rows):
    if not rows:return
    path.parent.mkdir(parents=True,exist_ok=True);tmp=path.with_suffix('.tmp')
    with tmp.open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
    os.replace(tmp,path)

def digest(x):return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(',',':')).encode()).hexdigest()[:24]
def init():
    global INST
    INST={i.number:i for i in load_thpack9(ROOT/'thpack9.txt')}

def check(c):
    assert 0<c['p_end']<c['p0']<1
    assert 0<=c['p_swap']<=1 and 0<=c['p_insert']<=1 and c['p_swap']+c['p_insert']<=1
    assert all(0<=c[k]<=1 for k in ('p_global','partner_global','shuffle_prob'))
    assert 0<=c['objective_lambda']<1 and c['fallback_delta']>0 and c['mu_factor']>0
    assert all(type(c[k]) is int and c[k]>0 for k in ('levels','calibration_samples','window','screen_attempts','anchor_pool','partner_pool'))
    assert c['repack_kmax']>=2 and c['repack_trials']>=0

def score(i,p,l):return p.bin_count-l*sum((sum(i.items[x.uid].volume for x in b)/i.volume)**2 for b in p.bins)/p.bin_count

def base_for(i,l):
    key=(i.number,l)
    if key not in BASES:
        t=time.perf_counter();p=decode(i,default_order(i),objective_lambda=l);validate(i,p);BASES[key]=(p,time.perf_counter()-t)
    return BASES[key]

def compute(job):
    case,method,seed,cfg,save=job;check(cfg);i=INST[case];lam=cfg['objective_lambda'];base,base_s=base_for(i,lam)
    p=dict(cfg);p['mu']=max(1,round(len(i.items)*p.pop('mu_factor')));t=time.perf_counter()
    if method=='A0':
        best=base;counts=dict.fromkeys(COUNTERS,0);counts['decoder_calls']=1;trace=[];sched={};reason='construction';elapsed=base_s
    else:
        r=solve(i,seed,'A3' if method=='A2' else method,p,base);elapsed=time.perf_counter()-t
        best,counts,trace,sched,reason=(r[k] for k in ('best','counters','trace','schedule','stop_reason'))
        assert counts['attempted']==counts['accepted']+counts['rejected']==sum(counts[o+'_attempts'] for o in OPERATORS)
        assert counts['decoder_calls']==counts['calibration_calls']+counts['search_calls']+counts['repack_calls']
        assert counts['repack_attempts']==counts['repack_calls']+counts['repack_volume_skips']+counts['repack_no_subset']
        assert (reason=='lower_bound' and best.bin_count==i.lower_bound) or (reason=='temperature' and counts['attempted']==p['levels']*p['mu'])
        assert method!='A1' or counts['repack_attempts']==0
    validate(i,best);assert i.lower_bound<=best.bin_count<=base.bin_count
    assert math.isclose(best.value,score(i,best,lam),abs_tol=1e-9,rel_tol=0) and best.value<=base.value+1e-9
    row=dict(case=case,method=method,seed=seed,n=len(i.items),volume_lb=i.lower_bound,ffd_bins=base.bin_count,bins=best.bin_count,gain=base.bin_count-best.bin_count,score=best.value,common_score=score(i,best,.2),mean_util=sum(x.volume for x in i.items)/(i.volume*best.bin_count),runtime_s=elapsed,baseline_s=base_s,stop_reason=reason,valid=True)
    row.update(cfg);row['p_rotation']=round(1-cfg['p_swap']-cfg['p_insert'],12);row.update({'schedule_'+k:v for k,v in sched.items()});row.update(counts)
    return dict(row=row,placements=pack_to_rows(i,best) if save else [],trace=trace if save else [])

def preflight(out,cfg,include):
    init();rows=[];eligible=[]
    for case,i in sorted(INST.items()):
        row=dict(case=case,n=len(i.items),dims='x'.join(map(str,i.dims)),volume_lb=i.lower_bound,repairs='; '.join(i.repairs))
        try:
            b,_=base_for(i,cfg['objective_lambda']);row['ffd_bins']=b.bin_count
            for ps,pi in ((1,0),(0,1),(0,0)):
                smoke=dict(cfg,p_swap=ps,p_insert=pi,levels=1,mu_factor=.01,calibration_samples=2,repack_trials=1)
                compute((case,'A2',0,smoke,False))
            if i.repairs and not include:row.update(status='excluded',reason='Raw rotation flag missing; strict input policy')
            else:eligible.append(case);row.update(status='eligible',reason='')
        except Exception as e:row.update(status='excluded',reason=f'{type(e).__name__}: {e}')
        rows.append(row)
    table(out/'preflight.csv',rows);print('Preflight:',len(eligible),'eligible; excluded:',[(r['case'],r['reason']) for r in rows if r['status']=='excluded'],flush=True)
    return eligible

class Runner:
    def __init__(self,out,pool):self.out=out;self.pool=pool;self.started=time.perf_counter()
    def batch(self,jobs,label):
        paths=[self.out/'cache'/f'{digest(j)}.json' for j in jobs];res=[None]*len(jobs);pending={}
        for k,(j,p) in enumerate(zip(jobs,paths)):
            if p.exists():res[k]=read(p)
            else:pending[self.pool.submit(compute,j)]=k
        print(f'{label}: {len(jobs)} runs ({len(pending)} new)',flush=True);done=len(jobs)-len(pending);errors=[]
        for f in as_completed(pending):
            k=pending[f]
            try:res[k]=f.result();atomic(paths[k],res[k])
            except Exception as e:errors.append(dict(job=str(jobs[k]),error=str(e),trace=traceback.format_exc()))
            done+=1
            if done%10==0 or done==len(jobs):print(f'  {done}/{len(jobs)} | session {(time.perf_counter()-self.started)/3600:.2f} h',flush=True)
        if errors:
            table(self.out/'errors'/f'{label}.csv',errors);raise RuntimeError(f'{label}: failed runs; selection stopped, see errors/. Valid runs cached.')
        return res

def summary(rows):
    def avg(k):return st.mean(r[k] for r in rows)
    d=dict(runs=len(rows),mean_bins=avg('bins'),sd_bins=st.pstdev(r['bins'] for r in rows),mean_gain=avg('gain'),mean_common_score=avg('common_score'),mean_runtime_s=avg('runtime_s'),mean_decoder_calls=avg('decoder_calls'),mean_util=avg('mean_util'),fallback_rate=st.mean(bool(r.get('schedule_calibration_fallback',False)) for r in rows if r.get('schedule_calibration_samples',0)>0) if any(r.get('schedule_calibration_samples',0)>0 for r in rows) else None,repack_attempts=sum(r['repack_attempts'] for r in rows),repack_successes=sum(r['repack_successes'] for r in rows))
    for o in OPERATORS:
        n=sum(r[o+'_attempts'] for r in rows);d[o+'_attempts']=n
        for m in ('improved','neutral','accepted','bin_reduced','best_improved'):
            v=sum(r[o+'_'+m] for r in rows);d[o+'_'+m]=v;d[o+'_'+m+'_rate']=v/n if n else None
    return d

def rank(r):return (round(r['mean_bins'],10),round(r['mean_common_score'],10),r['mean_decoder_calls'])
def batchrows(runner,cases,seeds,method,cfg,label):return [x['row'] for x in runner.batch([(i,method,s,cfg,False) for i in cases for s in seeds],label)]
def tune(runner,stages,current,cases,seeds,method,prefix,history,quick):
    for idx,stage in enumerate(stages,1):
        name=stage['name'];label=f'{prefix}_{idx:02d}_{name}';opts=stage.get('options') or [{name:v} for v in stage['values']]
        if quick:opts=opts[:1]
        cfgs=list({digest(c):c for c in [dict(current)]+[dict(current,**x) for x in opts]}.values());sums=[];raw=[];ref=None
        for j,cfg in enumerate(cfgs):
            cid=f'C{j:02d}';rows=batchrows(runner,cases,seeds,method,cfg,label+'_'+cid);raw.extend(dict(candidate=cid,**r) for r in rows)
            if ref is None:ref=rows
            diffs=[a['bins']-b['bins'] for a,b in zip(rows,ref)]
            sums.append(dict(candidate=cid,config_id=digest(cfg),**cfg,p_rotation=round(1-cfg['p_swap']-cfg['p_insert'],12),**summary(rows),wins=sum(x<0 for x in diffs),ties=sum(x==0 for x in diffs),losses=sum(x>0 for x in diffs),delta_mean_bins_vs_incumbent=st.mean(diffs)))
        win=min(range(len(sums)),key=lambda j:rank(sums[j]))
        for j,s in enumerate(sums):s['selected']=j==win
        dest=runner.out/'tuning'/label;table(dest/'runs.csv',raw);table(dest/'comparison.csv',sums)
        # Paired per-case summaries avoid mixing between-case size variability with seed variability.
        table(dest/'case_comparison.csv',[dict(candidate=s['candidate'],case=i,**summary([r for r in raw if r['candidate']==s['candidate'] and r['case']==i])) for s in sums for i in cases])
        history.append(dict(stage=label,method=method,changed=json.dumps({k:v for k,v in cfgs[win].items() if v!=current[k]}),**sums[win]));table(runner.out/'tuning'/'selection_history.csv',history)
        tuning_figures(dest, sums, name, method)
        figure_index(runner.out)
        current=cfgs[win];print(label,'selected',sums[win]['candidate'],'mean bins',sums[win]['mean_bins'],flush=True)
    return current

def confirm(runner, cases, seeds, method, candidates, label):
    """Fresh paired seeds; compare entire configurations, keep reference on tie."""
    cfgs=list({digest(c):c for c in candidates}.values()); sums=[]; raw=[]; ref=None
    for j,cfg in enumerate(cfgs):
        cid=f'C{j:02d}';rows=batchrows(runner,cases,seeds,method,cfg,label+'_'+cid)
        raw.extend(dict(candidate=cid,**r) for r in rows)
        if ref is None:ref=rows
        diffs=[a['bins']-b['bins'] for a,b in zip(rows,ref)]
        sums.append(dict(candidate=cid,config_id=digest(cfg),**cfg,p_rotation=round(1-cfg['p_swap']-cfg['p_insert'],12),**summary(rows),wins=sum(x<0 for x in diffs),ties=sum(x==0 for x in diffs),losses=sum(x>0 for x in diffs),delta_mean_bins_vs_incumbent=st.mean(diffs)))
    win=min(range(len(sums)),key=lambda j:rank(sums[j]))
    for j,row in enumerate(sums):row['selected']=j==win
    dest=runner.out/'confirmation'/label;table(dest/'runs.csv',raw);table(dest/'comparison.csv',sums)
    table(dest/'case_comparison.csv',[dict(candidate=s['candidate'],case=i,**summary([r for r in raw if r['candidate']==s['candidate'] and r['case']==i])) for s in sums for i in cases])
    tuning_figures(dest,sums,'whole configuration',method)
    figure_index(runner.out)
    atomic(dest/'decision.json',dict(reference=cfgs[0],candidate=cfgs[-1],selected=cfgs[win],selected_id=sums[win]['candidate'],seeds=seeds))
    print(label,'confirmed',sums[win]['candidate'],flush=True)
    return cfgs[win]

def final(runner,cases,dev,seeds,other,shared,proposed):
    jobs=[]
    for i in cases:
        jobs.append((i,'A0',-1,shared,True))
        for m,c in [('A1',shared),('A2',proposed)]:
            jobs.extend((i,m,s,c,True) for s in (seeds if i in dev else [other]))
    rows=[];out=runner.out/'final'
    families=({1,2},{3,4,5},{6,7,8},{9,10,11},{12,13,14},{15,16,17},{18,19,20},{21,22,23},{24,25,26},{27,28},{29,30,31},{32,33,34},{35,36},{37,38,39},{40,41},{42,43,44},{45,46,47})
    within=set().union(*(f for f in families if f.intersection(dev)))-set(dev)
    for x in runner.batch(jobs,'final'):
        r=x['row'];r=dict(split='development' if r['case'] in dev else 'other',family_split='development' if r['case'] in dev else 'within_family' if r['case'] in within else 'across_family',**r);rows.append(r);stem=f"case_{r['case']:02d}_{r['method']}_seed_{r['seed']}"
        table(out/'placements'/f'{stem}.csv',x['placements']);table(out/'traces'/f'{stem}.csv',x['trace'])
    table(out/'runs.csv',rows);sums=[];pairs=[]
    for i in cases:
        for m in ('A0','A1','A2'):
            g=[r for r in rows if r['case']==i and r['method']==m];sums.append(dict(case=i,split=g[0]['split'],family_split=g[0]['family_split'],method=m,best_bins=min(r['bins'] for r in g),worst_bins=max(r['bins'] for r in g),**summary(g)))
        for a in [r for r in rows if r['case']==i and r['method']=='A1']:
            b=next(r for r in rows if r['case']==i and r['method']=='A2' and r['seed']==a['seed']);pairs.append(dict(case=i,split=a['split'],seed=a['seed'],A1_bins=a['bins'],A2_bins=b['bins'],A2_gain=a['bins']-b['bins']))
    table(out/'case_summary.csv',sums);table(out/'paired_A1_A2.csv',pairs)
    agg=[]
    for split in ('development','other','within_family','across_family','all'):
        for m in ('A0','A1','A2'):
            g=[r for r in sums if r['method']==m and (split=='all' or r['split']==split or r['family_split']==split)]
            if g:agg.append(dict(split=split,method=m,cases=len(g),sum_case_mean_bins=sum(r['mean_bins'] for r in g),sum_case_best_bins=sum(r['best_bins'] for r in g),mean_case_runtime_s=st.mean(r['mean_runtime_s'] for r in g)))
    table(out/'aggregate.csv',agg)
    paired_stats=[]; case_pairs=[]
    for i in cases:
        g=[r['A2_gain'] for r in pairs if r['case']==i]
        case_pairs.append(dict(case=i,split='development' if i in dev else 'other',pairs=len(g),mean_A2_gain=st.mean(g),wins=sum(x>0 for x in g),ties=sum(x==0 for x in g),losses=sum(x<0 for x in g)))
    table(out/'paired_case_effects.csv',case_pairs)
    for split in ('development','other','all'):
        g=[r for r in case_pairs if split=='all' or r['split']==split]
        if not g:continue
        win=sum(r['mean_A2_gain']>1e-10 for r in g);loss=sum(r['mean_A2_gain']<-1e-10 for r in g);n=win+loss
        p=min(1.,2*sum(math.comb(n,j) for j in range(min(win,loss)+1))/2**n) if n else 1.
        paired_stats.append(dict(split=split,cases=len(g),mean_case_A2_gain=st.mean(r['mean_A2_gain'] for r in g),case_wins=win,case_ties=len(g)-n,case_losses=loss,paired_seed_wins=sum(r['wins'] for r in g),paired_seed_ties=sum(r['ties'] for r in g),paired_seed_losses=sum(r['losses'] for r in g),exploratory_case_sign_test_p=p))
    table(out/'paired_summary.csv',paired_stats)
    final_figures(out,rows,sums,pairs,agg,INST);print('Final:',len(rows),'validated runs',flush=True)
    return rows

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--workers',type=int,default=min(4,os.cpu_count() or 1));ap.add_argument('--out',type=Path);ap.add_argument('--include-repaired',action='store_true');ap.add_argument('--preflight-only',action='store_true');ap.add_argument('--quick',action='store_true');a=ap.parse_args()
    if a.workers<1:ap.error('workers must be positive')
    out=(a.out or ROOT/('results_smoke' if a.quick else 'results_extended')).resolve();out.mkdir(parents=True,exist_ok=True)
    conf=read(ROOT/'tuning_config.json');default=conf['defaults'];check(default)
    files=('run_extended.py','report_graphs.py','analysis_extended.py','packing3d_tuned.py','group_solver_tuned.py','thpack9.txt','tuning_config.json')
    man=dict(hashes={f:hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in files},quick=a.quick,include_repaired=a.include_repaired,python=sys.version,platform=platform.platform())
    mp=out/'manifest.json'
    if mp.exists() and read(mp)!=man:raise RuntimeError('Incompatible output; use a new --out directory.')
    atomic(mp,man);eligible=preflight(out,default,a.include_repaired)
    if a.preflight_only:return
    dev=conf['development_cases'];seeds=conf['tuning_seeds'];final_seeds=conf['final_seeds']; confirmation_seeds=conf['confirmation_seeds']
    assert not (set(seeds)&set(confirmation_seeds) or set(seeds)&set(final_seeds) or set(confirmation_seeds)&set(final_seeds))
    if not set(dev)<=set(eligible):raise RuntimeError('Development case excluded; revise development_cases explicitly. See preflight.csv.')
    if a.quick:dev=[24];eligible=[24,26];default=dict(default,levels=1,mu_factor=.01,calibration_samples=2);seeds=[0];confirmation_seeds=[20];final_seeds=[100]
    history=[]
    with ProcessPoolExecutor(max_workers=a.workers,initializer=init) as pool:
        runner=Runner(out,pool)
        # First batch is reused by the first tuning stage, not extra search.
        t=time.perf_counter(); pilot=batchrows(runner,dev,seeds,'A1',default,'pilot')
        pilot_elapsed=time.perf_counter()-t
        table(out/'pilot.csv',pilot)
        if not (out/'pilot_timing.json').exists():atomic(out/'pilot_timing.json',dict(batch_wall_s=pilot_elapsed,mean_worker_s=st.mean(r['runtime_s'] for r in pilot),workers=a.workers,n=len(pilot),note='First pilot batch wall time. Extrapolation is approximate.'))
        print(f'Pilot mean worker seconds: {st.mean(r["runtime_s"] for r in pilot):.2f}; batch wall seconds: {pilot_elapsed:.2f}',flush=True)
        screened_shared=tune(runner,conf['shared_stages'],default,dev,seeds,'A1','shared',history,a.quick)
        shared=confirm(runner,dev,confirmation_seeds,'A1',[default,screened_shared],'shared_confirmation')
        screened_proposed=tune(runner,conf['repack_stages'],shared,dev,seeds,'A2','repack',history,a.quick)
        proposed=confirm(runner,dev,confirmation_seeds,'A2',[shared,screened_proposed],'repack_confirmation')
        atomic(out/'selected_parameters.json',dict(A1=shared,A2=proposed,A0={'objective_lambda':shared['objective_lambda']}))
        joint=[]
        for m,c in [('A1',shared),('A2',proposed)]:
            for tag,cfg in [('original',default),('selected',c)]:
                joint.extend(dict(configuration=tag,**r) for r in batchrows(runner,dev,confirmation_seeds,m,cfg,f'joint_{m}_{tag}'))
        table(out/'tuning'/'joint_runs.csv',joint)
        js=[dict(method=m,configuration=t,**summary([r for r in joint if r['method']==m and r['configuration']==t])) for m in ('A1','A2') for t in ('original','selected')]
        table(out/'tuning'/'joint_comparison.csv',js);confirmation_figure(out/'tuning',js)
        final_rows=final(runner,eligible,dev,final_seeds,conf['other_seed'],shared,proposed)
        # Predeclared independent seed subset; never used to select parameters.
        holdout_seeds=final_seeds[:3];hr=[];hs=[]
        for m in ('A1','A2'):
            orig=batchrows(runner,dev,holdout_seeds,m,default,f'holdout_{m}_original')
            selected={(r['case'],r['seed']):r for r in final_rows if r['method']==m}
            for r in orig:
                v=selected[r['case'],r['seed']];hr.append(dict(method=m,case=r['case'],seed=r['seed'],original_bins=r['bins'],selected_bins=v['bins'],gain=r['bins']-v['bins'],original_common_score=r['common_score'],selected_common_score=v['common_score'],original_runtime_s=r['runtime_s'],selected_runtime_s=v['runtime_s'],original_decoder_calls=r['decoder_calls'],selected_decoder_calls=v['decoder_calls']))
            g=[r for r in hr if r['method']==m];hs.append(dict(method=m,runs=len(g),mean_original_bins=st.mean(r['original_bins'] for r in g),mean_selected_bins=st.mean(r['selected_bins'] for r in g),mean_gain=st.mean(r['gain'] for r in g),wins=sum(r['gain']>0 for r in g),ties=sum(r['gain']==0 for r in g),losses=sum(r['gain']<0 for r in g)))
        table(out/'final'/'tuning_holdout_pairs.csv',hr);table(out/'final'/'tuning_holdout_summary.csv',hs);holdout_figure(out/'final',hs);figure_index(out)
        atomic(out/'completion.json',dict(completed=True,session_hours=(time.perf_counter()-runner.started)/3600,eligible_cases=eligible,development_cases=dev,tuning_seeds=seeds,confirmation_seeds=confirmation_seeds,final_seeds=final_seeds,quick=a.quick))

if __name__=='__main__':main()
