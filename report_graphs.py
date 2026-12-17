"""Publication-ready vector graphics, generated directly from completed experiment rows.
No external Python package needed. Optional PNG export: inkscape or cairosvg separately.
"""
import statistics as st
from html import escape
from pathlib import Path
from analysis_extended import svg, plots, final_plots
import csv
C=['#66788a','#245ea6','#17806d','#bc741d','#7955a2']
def tx(x,y,t,size=12,anchor='start',fill='#243244',weight='normal'):
    return f'<text x="{x}" y="{y}" font-size="{size}" text-anchor="{anchor}" fill="{fill}" font-weight="{weight}">{escape(str(t))}</text>'
def bars(path,title,labels,series,unit,foot='',chosen=None):
    # horizontal grouped bars, honest zero baseline, value annotations
    n=len(labels); k=len(series); W=1100; left=320; right=1010; step=max(35,k*24+12); H=105+step*n+45
    vals=[float(v) for _,a in series for v in a if v is not None]; maxv=max([0]+vals);minv=min([0]+vals);span=max(maxv-minv,1e-9); lo=minv-.03*span if minv<0 else 0;hi=maxv+.13*span if maxv else max(1,.13*span); f=lambda v:left+(v-lo)/(hi-lo)*(right-left)
    body=tx(22,30,title,20,weight='bold')+tx(22,52,unit,12)
    for j in range(6):
        a=lo+(hi-lo)*j/5;x=f(a);body+=f'<line x1="{x}" x2="{x}" y1="75" y2="{75+n*step}" stroke="#dce3eb"/>'+tx(x,91+n*step,f'{a:.3g}',10,'middle')
    for i,label in enumerate(labels):
        y=75+i*step;body+=tx(22,y+step/2+4,label,12,weight='bold' if chosen==i else 'normal')
        for j,(name,arr) in enumerate(series):
            v=arr[i]
            if v is None:continue
            v=float(v);x=min(f(0),f(v));w=abs(f(v)-f(0));yy=y+5+j*24;color=C[j%len(C)]
            body+=f'<rect x="{x}" y="{yy}" width="{max(w,0.5)}" height="16" fill="{color}"/>'+tx(f(v)+(5 if v>=0 else -5),yy+12,f'{v:.4g}',11,'start' if v>=0 else 'end')
    for j,(name,_) in enumerate(series):
        x=22+j*205;body+=f'<rect x="{x}" y="{H-43}" width="12" height="12" fill="{C[j%len(C)]}"/>'+tx(x+18,H-32,name,11)
    body+=tx(22,H-12,foot,10)
    svg(path,body,W,H)
def label(r,name):
    if name=='operator_mix':return f"{r['candidate']}: S/I/R {r['p_swap']:.0%}/{r['p_insert']:.0%}/{r['p_rotation']:.0%}"
    if name=='whole configuration':return r['candidate']+(' — reference' if r['candidate']=='C00' else ' — screened winner')
    return f"{r['candidate']}: {name} = {r[name]}"
def tuning_figures(dest,rows,name,method):
    labels=[label(r,name)+(' *' if r['selected'] else '') for r in rows]; winner=next(i for i,r in enumerate(rows) if r['selected']);p=dest/'figures';foot='* Selected by mean bins, common score, then decoder calls. Same paired cases/seeds.'
    bars(p/'mean_bins.svg',f'{method} | {name}: solution quality',labels,[('Mean bins',[r['mean_bins'] for r in rows])],'Mean container count (lower is better)',foot,winner)
    bars(p/'common_score.svg',f'{method} | {name}: common objective',labels,[('Common objective',[r['mean_common_score'] for r in rows])],'All candidates scored with lambda = 0.2',foot,winner)
    bars(p/'runtime.svg',f'{method} | {name}: runtime',labels,[('Mean runtime (s)',[r['mean_runtime_s'] for r in rows])],'Worker elapsed seconds; contention may affect comparisons',foot,winner)
    bars(p/'paired_delta.svg',f'{method} | {name}: paired change',labels,[('Mean bin difference',[r['delta_mean_bins_vs_incumbent'] for r in rows])],'Candidate minus incumbent/reference (negative is better)',foot,winner)
    bars(p/'operator_improvement.svg',f'{method} | {name}: operator improvement',labels,[(o.title(),[100*r[o+'_improved_rate'] if r[o+'_improved_rate'] is not None else None for r in rows]) for o in ('swap','insert','rotation')],'Improving proposals / attempted proposals (%)','Blank = operator was not attempted. Not a causal measure.')
def confirmation_figure(out,rows):
    labs=[r['method']+' '+r['configuration'] for r in rows]
    bars(out/'figures'/'original_vs_selected.svg','Original versus confirmed configurations',labs,[('Mean bins',[r['mean_bins'] for r in rows])],'Mean container count on confirmation seeds','Development cases reused; not an independent case-level test.')
def final_figures(out,rows,sums,pairs,agg,instances):
    p=out/'figures'; methods=['A0','A1','A2'];cases=sorted({r['case'] for r in rows});dev=sorted({r['case'] for r in rows if r['split']=='development'});other=[i for i in cases if i not in dev]; lookup={(r['case'],r['method']):r for r in sums}
    for name,ids in [('development',dev),('other',other)]:
        if not ids:continue
        labs=[f'Case {i:02d}' for i in ids];foot='Development: repeated seeds.' if name=='development' else 'Other cases: one seed per SA method; not an estimate of variance.'
        for key,unit in [('mean_bins','Mean bin count (lower is better)'),('best_bins','Best observed bin count'),('mean_runtime_s','Mean worker runtime (seconds)'),('mean_util','Mean volume utilization (fraction)'),('mean_gain','Mean bins saved versus FFD')]:
            bars(p/f'{name}_{key}.svg',f'{name.title()} cases | {key.replace("_"," ")}',labs,[(m,[lookup[i,m][key] for i in ids]) for m in methods],unit,foot)
        bars(p/f'{name}_paired_gain.svg',f'{name.title()} cases | paired A2 gain',labs,[('Mean A1 − A2 bins',[st.mean(r['A2_gain'] for r in pairs if r['case']==i) for i in ids])],'Positive = A2 uses fewer bins',foot)
    for split in ('development','other','within_family','across_family','all'):
        g=[r for r in agg if r['split']==split]
        if g:bars(p/f'{split}_aggregate.svg',f'{split.replace("_"," ").title()} | total of case means',[r['method'] for r in g],[('Sum of case means',[r['sum_case_mean_bins'] for r in g])],'Each case contributes equally; lower is better')
    for split in ('development','other'):
        g=[r for r in rows if r['split']==split and r['method']!='A0']
        if not g:continue
        labs=[f'{m} / {o}' for m in methods[1:] for o in ('swap','insert','rotation')];den=[];series=[]
        for metric in ('accepted','improved','neutral','bin_reduced'):
            vals=[]
            for m in methods[1:]:
                for o in ('swap','insert','rotation'):
                    rr=[r for r in g if r['method']==m];d=sum(r[o+'_attempts'] for r in rr);vals.append(100*sum(r[o+'_'+metric] for r in rr)/d if d else None)
            series.append((metric,vals))
        bars(p/f'{split}_operators.svg',f'{split.title()} | operator behavior',labs,series,'Percentage of proposed moves','Pooled rates; operators can differ in proposal difficulty.')
    # Reuse audited dependency-free plots for seed distributions and convergence.
    adapted=[dict(r,id=f'case_{r["case"]:02d}',variant=r['method'],total_s=r['runtime_s']+r['baseline_s'],gap_lb_pct=100*(r['bins']-r['volume_lb'])/r['volume_lb']) for r in rows if r['case'] in dev]
    if adapted:final_plots(out,adapted)
    # One predeclared representative final seed per development case.
    trace=[]
    for i in dev:
        for m in ('A1','A2'):
            rs=[r for r in rows if r['case']==i and r['method']==m];seed=min(r['seed'] for r in rs);f=out/'traces'/f'case_{i:02d}_{m}_seed_{seed}.csv'
            if not f.exists():continue
            with f.open(encoding='utf-8-sig') as h:
                for r in csv.DictReader(h):trace.append(dict({k:float(v) for k,v in r.items()},id=f'case_{i:02d}',variant=m,seed=seed,plot_seed=seed))
    if trace:plots(out,[],trace)
    a2=[r for r in rows if r['method']=='A2']; labs=[f'Case {i:02d}' for i in cases];
    bars(p/'repack_success.svg','A2 | repacking success by case',labs,[('Success rate (%)',[100*sum(r['repack_successes'] for r in a2 if r['case']==i)/sum(r['repack_attempts'] for r in a2 if r['case']==i) if sum(r['repack_attempts'] for r in a2 if r['case']==i) else None for i in cases])],'Successful repacks / attempted repacks (%)','Blank means no repacking trials occurred.')
    for i in dev:
        candidates=[r for r in rows if r['case']==i and r['method']=='A2']; best=min(candidates,key=lambda r:(r['bins'],r['common_score'],r['seed']))
        packing_figure(p/f'case_{i:02d}_best_A2_packing.svg',out/'placements'/f'case_{i:02d}_A2_seed_{best["seed"]}.csv',instances[i].dims,best)

def holdout_figure(out,rows):
    bars(out/'figures'/'tuning_holdout.svg','Original versus tuned: unused final seeds',[r['method'] for r in rows], [('Original',[r['mean_original_bins'] for r in rows]),('Tuned',[r['mean_selected_bins'] for r in rows])], 'Mean bins; paired final seeds never used in tuning or confirmation','Same development cases, new seeds; not independent cases.')

def packing_figure(path,source,dims,best):
    with source.open(encoding='utf-8-sig') as h: rr=[{k:int(v) for k,v in r.items()} for r in csv.DictReader(h)]
    L,W,H=dims; k=best['bins']; cols=4; scale=min(190/(.866*(L+W)),150/(.5*(L+W)+H)); cellw=250;cellh=210;w=cols*cellw;h=80+((k+cols-1)//cols)*cellh
    body=tx(20,29,f"Case {best['case']:02d} | best observed A2 | seed {best['seed']} | {k} bins",20,weight='bold')+tx(20,49,'Wireframes show true bin dimensions. Colors identify product types; occlusion is expected.',11)
    for b in range(1,k+1):
        x0=(b-1)%cols*cellw+cellw/2; y0=80+(b-1)//cols*cellh+H*scale+10
        def project(x,y,z):return (x0+scale*.866*(x-y-(L-W)/2),y0+scale*(.5*(x+y)-z))
        def poly(points,color,opacity=.8):
            pts=' '.join(f'{x:.2f},{y:.2f}' for x,y in (project(*q) for q in points));return f'<polygon points="{pts}" fill="{color}" fill-opacity="{opacity}" stroke="#354152" stroke-width=".6"/>'
        g=[r for r in rr if r['container']==b];vol=sum(r['length']*r['width']*r['height'] for r in g);body+=tx(x0,y0-H*scale-5,f'Bin {b} · {len(g)} items · {vol/(L*W*H):.1%}',11,'middle')
        for r in sorted(g,key=lambda r:(-(r['x']+r['y']),r['z'])):
            x,y,z=r['x'],r['y'],r['z'];X,Y,Z=x+r['length'],y+r['width'],z+r['height'];c=C[(r['item_type']-1)%len(C)]
            body+=poly([(x,y,z),(X,y,z),(X,y,Z),(x,y,Z)],c,.65)+poly([(X,y,z),(X,Y,z),(X,Y,Z),(X,y,Z)],c,.85)+poly([(x,y,Z),(X,y,Z),(X,Y,Z),(x,Y,Z)],c,.95)
        v=[(x,y,z) for z in (0,H) for y in (0,W) for x in (0,L)]
        for j in range(8):
            for bit in (1,2,4):
                q=j^bit
                if j<q:
                    a1,a2=project(*v[j]),project(*v[q]);body+=f'<line x1="{a1[0]}" y1="{a1[1]}" x2="{a2[0]}" y2="{a2[1]}" stroke="#4b5563" stroke-width=".7" stroke-opacity=".75"/>'
    svg(path,body,w,h)

def figure_index(root):
    # Report browser includes all tuning, confirmation, final charts.
    files=sorted(root.glob('**/figures/*.svg'));html=['<!doctype html><meta charset="utf-8"><title>THPACK9 figures</title><style>body{font:16px Arial;margin:32px;max-width:1100px}img{max-width:100%;border:1px solid #ddd}h2{font-size:17px}</style><h1>THPACK9 experiment figures</h1><p>Generated from completed experiment CSV data. SVG files are vector graphics suitable for Word.</p>']
    for f in files:
        rel=f.relative_to(root).as_posix();html.append(f'<h2>{escape(rel)}</h2><a href="{escape(rel)}"><img loading="lazy" src="{escape(rel)}"></a>')
    (root/'figures_index.html').write_text('\n'.join(html),encoding='utf8')
