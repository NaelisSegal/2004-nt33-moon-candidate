"""final limits: worst of the two level treatments, divided by the share of a planted halo that comes back. usage: final.py CO2=0.x CH4=0.x CO=0.x"""
import sys,csv; sys.path.insert(0,'src'); import comb; from stack import *; from sublime import Z,T as TT
F={k:float(v) for k,v in (a.split('=') for a in sys.argv[1:])}
def both(tag):
    o={}
    for v in '13':
        comb.VER=v
        for r in table(load(tag)): o.setdefault((r['t'],r['grat'],r['gas']),{})[v]=r
    return o
R={**both('s1'),**both('g1')}; best={}; rows=[]
for (t,gr,g),x in R.items():
    if len(x)<2: continue
    a,b=x['1'],x['3']; e=max(a['EQ'],b['EQ'])/F[g]; L=5*e; r=a['r']; passes=all(y['sn']>=5 and y['okexp'] and y['okpk'] for y in (a,b)); look=all(y['sn']>=3.5 and y['okexp'] and y['okpk'] for y in (a,b))
    z=Z(g,TT(g,r,1.)); rows.append(dict(object=t,grating=gr,gas=g,sun_au=round(r,1),exposures=a['n'],strength_v1=round(a['sn'],1),strength_v3=round(b['sn'],1),leak_that_would_be_seen=f'{L:.1e}',same_as_bare_ice_km2=f'{L/z/1e6:.1e}',flag='CANDIDATE' if passes else 'look closer' if look else ''))
    if (t,g) not in best or L<best[t,g][0]: best[t,g]=(L,r,L/z/1e6,gr)
rows.sort(key=lambda r:(r['gas'],r['sun_au'])); w=csv.DictWriter(open('results/limits.csv','w',newline=''),rows[0]); w.writeheader(); w.writerows(rows)
print([ (r['object'],r['gas'],r['strength_v1'],r['strength_v3'],r['flag']) for r in rows if r['flag']])
for g in L0:
    for n,lo,hi in (('under 15 au',0,15),('15-25 au',15,25),('25-35 au',25,35),('35-50 au',35,50),('beyond 50 au',50,200)):
        v=sorted((x for (t,gg),x in best.items() if gg==g and lo<=x[1]<hi)); 
        if v: q=np.array([x[0] for x in v]); k=np.array([x[2] for x in v]); nm=[t for (t,gg),x in best.items() if gg==g and x is v[0]][0]; print(f"{g:4s}{n:13s} n {len(v):2d}  best {q[0]:.1e} ({nm}, {v[0][3]})  typical {np.median(q):.1e}  worst {q[-1]:.1e}   bare ice km2: best {k.min():.1e} typical {np.median(k):.1e}")
