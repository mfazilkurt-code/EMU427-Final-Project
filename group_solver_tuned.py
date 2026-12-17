"""Shared temperature-controlled SA and optional bin-subset repacking.

The SA chain always uses a permutation and rotation hints. Repacking improves
an independent feasible incumbent; it does not pretend that a direct packing
can be encoded by the permutation decoder without loss.
"""
from dataclasses import replace
from math import exp, log, ceil, isfinite
from random import Random
from time import perf_counter
from packing3d_tuned import Instance, Item, Packing, decode, default_order, validate

IMPLEMENTED_VARIANTS = ('A3',)
COUNTERS = ('attempted','evaluated','accepted','improving','neutral','uphill_accepted',
            'rejected','cooling_steps','decoder_calls',
            'repack_attempts','repack_successes','calibration_calls','search_calls',
            'repack_calls','uphill_proposed','neutral_proposed','downhill_proposed',
            'swap_attempts','insert_attempts','rotation_attempts',
            'repack_volume_skips','repack_no_subset')
OPERATORS = ('swap','insert','rotation')
COUNTERS += tuple(f'{op}_{metric}' for op in OPERATORS for metric in
                  ('improved','neutral','accepted','bin_reduced','best_improved'))
EPS = 1e-12


def move(inst, order, hints, rng, window, params=None):
    """Common proposal distribution: 45% swap, 45% insert, 10% rotation.

    25% of order moves are global, otherwise the distance is at most window.
    Distinct rotation choices are used where possible. Proposals may be neutral.
    """
    params = params or {}
    ps, pi = params.get("p_swap", .45), params.get("p_insert", .45)
    a, h = list(order), list(hints)
    n = len(a)
    r = rng.random()
    if r >= ps + pi or n < 2:
        uid = rng.choice(a)
        m = len(inst.items[uid].rotations())
        if m > 1:
            h[uid] = (h[uid] + rng.randrange(1, m)) % m
        return a, h, 'rotation'
    i = rng.randrange(n)
    w = n-1 if rng.random() < params.get("p_global", .25) else min(window,n-1)
    lo, hi = max(0,i-w), min(n-1,i+w)
    j = rng.randrange(lo,hi)
    if j >= i: j += 1
    if r < ps:
        a[i],a[j] = a[j],a[i]
        op = 'swap'
    else:
        a.insert(j,a.pop(i))
        op = 'insert'
    return a,h,op



def empirical_temperature(deltas, p):
    """Solve mean(exp(-delta/T)) = p for strictly positive sampled deltas."""
    if not deltas or not 0 < p < 1 or min(deltas) <= 0:
        raise ValueError('Positive deltas and probability in (0,1) required')
    lo, hi = 0., max(deltas)/(-log(p))
    for _ in range(64):
        mid = (lo+hi)/2
        if sum(exp(-d/mid) for d in deltas)/len(deltas) < p: lo = mid
        else: hi = mid
    return (lo+hi)/2


def repack(inst, incumbent, rng, kmax=4, params=None):
    """One subset decoder call at most. Returns (packing, status).

    Anchor is drawn from the four least utilized bins. Partners are sampled
    from the remaining bins. Prefer subsets passing the volume feasibility
    test for eliminating a bin. Unselected bins remain geometrically unchanged.
    """
    params = params or {}
    lam = params.get("objective_lambda", .2)
    k = incumbent.bin_count
    if k < 2: return incumbent, 'no_subset'
    volumes = [sum(inst.items[p.uid].volume for p in b) for b in incumbent.bins]
    ranked = sorted(range(k),key=lambda i:(volumes[i],i))
    selected = None
    for _ in range(params.get("screen_attempts", 12)):
        size = rng.randint(2,min(kmax,k))
        anchor = rng.choice(ranked[:min(params.get("anchor_pool", 4),k)])
        # Half the pool is low-utilization; occasionally explore all bins.
        pool = ranked if rng.random() < params.get("partner_global", .5) else ranked[:max(size,min(k,params.get("partner_pool", 8)))]
        partners = [j for j in pool if j != anchor]
        if len(partners) < size-1: continue
        ids = sorted([anchor]+rng.sample(partners,size-1))
        if sum(volumes[j] for j in ids) <= (size-1)*inst.volume:
            selected = ids
            break
    if selected is None: return incumbent,'volume_skip'
    uids = [p.uid for j in selected for p in incumbent.bins[j]]
    sub = Instance(inst.number,inst.dims,tuple(Item(i,inst.items[u].type_id,inst.items[u].dims) for i,u in enumerate(uids)))
    order = default_order(sub)
    if rng.random() < params.get("shuffle_prob", .5): rng.shuffle(order)
    hints = [rng.randrange(len(x.rotations())) for x in sub.items]
    result = decode(sub,order,hints,objective_lambda=lam)
    if result.bin_count >= len(selected): return incumbent,'failed'
    bins = [[replace(p,bin_id=b) for p in group] for b,group in enumerate(g for j,g in enumerate(incumbent.bins) if j not in selected)]
    for group in result.bins:
        b = len(bins)
        bins.append([replace(p,uid=uids[p.uid],bin_id=b) for p in group])
    count = len(bins)
    score = count - lam/count*sum((sum(inst.items[p.uid].volume for p in b)/inst.volume)**2 for b in bins)
    candidate = Packing(bins,score)
    validate(inst,candidate)
    return candidate,'success'


def solve(inst, seed, variant, params, base):
    if variant not in ('A1',*IMPLEMENTED_VARIANTS): raise ValueError(variant)
    started = perf_counter()
    rng = Random(seed)
    cal_rng = Random(seed ^ 0x427CA1)
    rep_rng = Random(seed ^ 0x427BEF)
    repack_on = variant == 'A3'
    lam = params.get('objective_lambda', .2)
    mu = int(params['mu']); window = int(params.get('window',25))
    trials = int(params.get('repack_trials',2)); kmax = int(params.get('repack_kmax',4))
    if min(mu,window)<1 or trials<0 or kmax<2: raise ValueError('Invalid mechanism parameters')
    order, hints = default_order(inst), [0]*len(inst.items)
    cur = best = base
    counts = dict.fromkeys(COUNTERS,0)
    deltas = []
    # Explicit-temperature mode is retained for regression tests. Production
    # uses calibrated endpoints and a fixed number of geometric levels.
    if 'p0' in params:
        p0, pend = float(params['p0']),float(params['p_end'])
        levels = int(params['levels']); samples = int(params['calibration_samples'])
        if not 0 < pend < p0 < 1 or min(levels,samples)<1: raise ValueError('Invalid calibration')
        if best.bin_count > inst.lower_bound:
            for _ in range(samples):
                o,h,_ = move(inst,order,hints,cal_rng,window,params)
                d = decode(inst,o,h,objective_lambda=lam).value-base.value
                counts['calibration_calls'] += 1
                if d>EPS: deltas.append(d)
        # No observed uphill change: use a disclosed reference delta, not an
        # invented observation. Both endpoints remain finite and ordered.
        used = deltas or [params.get("fallback_delta", .01)]
        t0,end = empirical_temperature(used,p0),empirical_temperature(used,pend)
        alpha = (end/t0)**(1/levels)
    else:
        t0,end,alpha = (float(params[x]) for x in ('t0','t_end','alpha'))
        if not 0 < end < t0 or not 0 < alpha < 1: raise ValueError('Invalid temperatures')
        levels = ceil(log(end/t0)/log(alpha)-1e-12)
        samples = 0
    schedule = dict(t0=t0,t_end=end,alpha=alpha,levels=levels,mu=mu,
                    positive_samples=len(deltas),calibration_samples=counts['calibration_calls'],
                    calibration_fallback=bool(samples and not deltas))
    counts['decoder_calls'] = counts['calibration_calls']
    temp=t0; trace=[]
    def snapshot():
        trace.append(dict(time_s=perf_counter()-started,temp=temp,current_bins=cur.bin_count,
                          best_bins=best.bin_count,accepted=counts['accepted'],attempted=counts['attempted'],
                          uphill_proposed=counts['uphill_proposed'],uphill_accepted=counts['uphill_accepted'],
                          decoder_calls=counts['decoder_calls'],repack_successes=counts['repack_successes']))
    snapshot()
    for level in range(levels):
        if best.bin_count == inst.lower_bound: break
        for _ in range(mu):
            o,h,op = move(inst,order,hints,rng,window,params)
            cand=decode(inst,o,h,objective_lambda=lam)
            for key in ('attempted','evaluated','search_calls','decoder_calls',op+'_attempts'): counts[key]+=1
            delta=cand.value-cur.value
            if abs(delta)<=EPS: delta=0.
            counts['uphill_proposed' if delta>0 else 'downhill_proposed' if delta<0 else 'neutral_proposed']+=1
            if delta < 0: counts[op+'_improved'] += 1
            if delta == 0: counts[op+'_neutral'] += 1
            if cand.bin_count < cur.bin_count: counts[op+'_bin_reduced'] += 1
            # Draw for all proposals: paired seeds retain common random streams.
            r=rng.random()
            accept=delta<=0 or r<exp(-delta/temp)
            if accept:
                counts['accepted']+=1
                counts[op+'_accepted']+=1
                counts['improving' if delta<0 else 'neutral' if delta==0 else 'uphill_accepted']+=1
                cur,order,hints=cand,o,h
                if cand.value<best.value-EPS:
                    best=cand
                    counts[op+'_best_improved']+=1
            else:
                counts['rejected']+=1
            if best.bin_count==inst.lower_bound: break
        if repack_on and best.bin_count>inst.lower_bound:
            for _ in range(trials):
                counts['repack_attempts']+=1
                best,status=repack(inst,best,rep_rng,kmax,params)
                if status in ('success','failed'):
                    counts['repack_calls']+=1; counts['decoder_calls']+=1
                if status=='success': counts['repack_successes']+=1
                elif status=='volume_skip': counts['repack_volume_skips']+=1
                elif status=='no_subset': counts['repack_no_subset']+=1
                if best.bin_count==inst.lower_bound: break
        if best.bin_count!=inst.lower_bound:
            counts['cooling_steps']+=1
            temp=end if level+1==levels else t0*alpha**(level+1)
        snapshot()
    return dict(best=best,trace=trace,counters=counts,final_temp=temp,schedule=schedule,
                stop_reason='lower_bound' if best.bin_count==inst.lower_bound else 'temperature')
