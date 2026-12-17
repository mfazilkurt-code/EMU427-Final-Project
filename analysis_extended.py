"""Dependency-free SVG charts with actual run data only."""
from html import escape
from collections import defaultdict

def svg(path,body,w=1000,h=500):
    path.parent.mkdir(parents=True,exist_ok=True);path.write_text(f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}"><rect width="100%" height="100%" fill="white"/><g font-family="Arial,sans-serif" font-size="12" fill="#222">{body}</g></svg>',encoding='utf8')

def plots(out,agg,traces):
    colors=['#64748b','#2563eb','#059669','#d97706','#9333ea','#be123c','#0891b2','#4f46e5','#555']
    if agg:
        keys=sorted({(r['family'],r['n']) for r in agg});vs=sorted({r['variant'] for r in agg}); lookup={(r['family'],r['n'],r['variant']):r['mean_gap_lb_pct'] for r in agg};top=max(1,max(lookup.values()))*1.1
        w=max(1000,len(keys)*110);left=75;right=w-20;step=(right-left)/len(keys);bw=min(25,step/(len(vs)+1));body='<text x="20" y="25" font-size="18">Mean gap to volume lower bound (%) — not necessarily optimality gap</text>'
        for j in range(6):
            y=380-j*60;body+=f'<line x1="{left}" y1="{y}" x2="{right}" y2="{y}" stroke="#ddd"/><text x="{left-8}" y="{y+4}" text-anchor="end">{top*j/5:.1f}</text>'
        for i,k in enumerate(keys):
            x=left+(i+.5)*step
            for j,v in enumerate(vs):
                a=lookup.get((*k,v));
                if a is None:continue
                h=a/top*300;xx=x-len(vs)*bw/2+j*bw;body+=f'<rect x="{xx}" y="{380-h}" width="{bw-1}" height="{h}" fill="{colors[j%len(colors)]}"/>'
            body+=f'<text x="{x}" y="395" text-anchor="middle" font-size="10">{escape(k[0])}</text><text x="{x}" y="409" text-anchor="middle">{k[1]}</text>'
        for j,v in enumerate(vs):body+=f'<rect x="{20+(j%5)*190}" y="{430+(j//5)*22}" width="12" height="12" fill="{colors[j%len(colors)]}"/><text x="{36+(j%5)*190}" y="{440+(j//5)*22}" font-size="10">{escape(v)}</text>'
        svg(out/'figures/gap_comparison.svg',body,w,500)
    groups=defaultdict(list)
    for r in traces:
        if r['seed']==r.get('plot_seed',0):groups[(r['id'],r['variant'])].append(r)
    for (name,v),g in groups.items():
        g.sort(key=lambda r:r['attempted']);tm=max(1,max(r['attempted'] for r in g));body=f'<text x="20" y="22" font-size="17">{escape(name)} — {escape(v)} — seed {g[0]["seed"]}</text>'
        for ix,(label,keys) in enumerate([('Container count',['current_bins','best_bins']),('Temperature',['temp']),('Cumulative acceptance rates (%)',['rate','uphill_rate'])]):
            for r in g:
                r['rate']=100*r['accepted']/r['attempted'] if r['attempted'] else 0
                r['uphill_rate']=100*r['uphill_accepted']/r['uphill_proposed'] if r['uphill_proposed'] else 0
            values=[r[k] for k in keys for r in g];lo=min(values);hi=max(values);hi=max(hi,lo+1e-8);y0=65+ix*170
            body+=f'<text x="15" y="{y0-12}">{label}</text><path d="M75 {y0} V{y0+120} H950" fill="none" stroke="#555"/><text x="70" y="{y0+4}" text-anchor="end">{hi:.3g}</text><text x="70" y="{y0+120}" text-anchor="end">{lo:.3g}</text>'
            for j,k in enumerate(keys):
                pts=' '.join(f'{75+875*r["attempted"]/tm:.2f},{y0+120-120*(r[k]-lo)/(hi-lo):.2f}' for r in g);body+=f'<polyline points="{pts}" stroke="{colors[j+1]}" stroke-width="1.6" fill="none"/><text x="{745+j*110}" y="{y0-9}" fill="{colors[j+1]}">{k}</text>'
        body+=f'<text x="75" y="570">0</text><text x="950" y="570" text-anchor="end">{tm} attempted moves</text>'
        svg(out/'figures'/f'{name}_{v}_trace.svg',body,1000,590)


def final_plots(out,rows):
    """Per-instance mean counts and seed distributions, plus runtime tradeoff."""
    import statistics as st
    colors=['#64748b','#2563eb','#059669','#d97706','#9333ea']
    ids=sorted({r['id'] for r in rows}); vs=['A0','A1','A2' if any(r['variant']=='A2' for r in rows) else 'A3']
    for name in ids:
        groups=[[r for r in rows if r['id']==name and r['variant']==v] for v in vs]
        lb=groups[0][0]['volume_lb']; maximum=max(r['bins'] for g in groups for r in g)
        scale=290/max(1,maximum-lb); y=lambda x:350-(x-lb)*scale
        body=f'<text x="25" y="25" font-size="18">{escape(name)} — container count by variant</text><path d="M85 55 V350 H755" fill="none" stroke="#555"/><text x="75" y="354" text-anchor="end">{lb} LB</text>'
        for ix,(v,g) in enumerate(zip(vs,groups)):
            vals=sorted(r['bins'] for r in g); x=145+ix*135
            q1,med,q3=([vals[0]]*3 if len(vals)==1 else st.quantiles(vals,n=4,method='inclusive'))
            body+=f'<line x1="{x}" y1="{y(max(vals))}" x2="{x}" y2="{y(min(vals))}" stroke="#333"/><rect x="{x-24}" y="{y(q3)}" width="48" height="{max(1,y(q1)-y(q3))}" fill="{colors[ix]}" opacity=".6" stroke="#333"/><line x1="{x-24}" x2="{x+24}" y1="{y(med)}" y2="{y(med)}" stroke="#222" stroke-width="2"/>'
            for j,a in enumerate(vals): body+=f'<circle cx="{x+(j-(len(vals)-1)/2)*4}" cy="{y(a)}" r="3" fill="{colors[ix]}" stroke="white"/>'
            body+=f'<text x="{x}" y="375" text-anchor="middle">{v}</text><text x="{x}" y="394" text-anchor="middle">mean {st.mean(vals):.2f}</text><text x="{x}" y="412" text-anchor="middle">range {min(vals)}–{max(vals)}</text>'
        svg(out/'figures'/f'{name}_boxplot.svg',body,800,440)
    body='<text x="20" y="25" font-size="18">Mean runtime versus mean gap to volume bound</text><path d="M90 55 V380 H750" fill="none" stroke="#555"/><text x="420" y="425" text-anchor="middle">Mean total runtime (s)</text><text x="15" y="48">Gap (%)</text>'
    points=[(st.mean(r['total_s'] for r in rows if r['variant']==v),st.mean(r['gap_lb_pct'] for r in rows if r['variant']==v)) for v in vs]
    mx=max(t for t,g in points)*1.15 or 1; my=max(g for t,g in points)*1.15 or 1
    for j in range(6):
        x=90+660*j/5; y=380-325*j/5
        body+=f'<text x="{x}" y="398" text-anchor="middle">{mx*j/5:.2g}</text><text x="82" y="{y+4}" text-anchor="end">{my*j/5:.2g}</text>'
    for i,(t,g) in enumerate(points):
        x=90+660*t/mx;y=380-325*g/my
        body+=f'<circle cx="{x}" cy="{y}" r="6" fill="{colors[i]}"/><text x="{x+8}" y="{y-5}">{vs[i]}</text>'
    svg(out/'figures/runtime_gap.svg',body,800,450)
