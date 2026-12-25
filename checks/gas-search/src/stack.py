"""tables and stacks. usage: stack.py series_tag [plant_tag ...]"""
import sys,csv; sys.path.insert(0,'src'); from comb import *
EXCL={'2011JY31','2003HG57','2013KY18','2010KR59','LD2ATLAS'}; TOL={'CO2':.0201,'CH4':.0301,'CO':.0501}
G=json.load(open('results/geom.json')); g0={(v['t'],v['grat']):v for v in G.values()}
def load(tag):
    o={}
    for r in pickle.load(open(f'results/series_{tag}.pkl' if not tag.startswith('plant') else f'results/{tag}.pkl','rb')):
        if 'err' not in r and r['t'] not in EXCL: o.setdefault((r['t'],r['grat']),[]).append(r)
    return o
def ice(rs):
    w=rs[0]['w']; s=np.sum([r['spec'] for r in rs],0); m=lambda a,b:np.nanmedian(s[(w>a)&(w<b)]); x=np.array([4.0,4.46]); c=np.interp(4.265,x,[m(3.9,4.1),m(4.42,4.5)]); return 1-m(4.24,4.29)/c
def table(o):
    T=[]
    for k,rs in o.items():
        v=g0[k]; d=ice(rs) if 'spec' in rs[0] else np.nan
        for g in L0:
            s=combine(rs,g)
            if s is None: continue
            e=s['each']; e=e[np.isfinite(e)]; n=len(e); npos=(e>0).sum(); ok=npos>=(3 if n>=4 else n) if n>=2 else False
            T.append(dict(t=k[0],grat=k[1],gas=g,r=v['r'],d=v['d'],n=n,A=s['A'],E=s['E'],sn=s['sn'],npos=int(npos),peak=s['peak'],okexp=bool(ok),okpk=bool(abs(s['peak'])<=TOL[g]),maxw=s['maxw'],minw=s['minw'],Q=toQ(g,s['A'],v['r'],v['d']),EQ=toQ(g,s['E'],v['r'],v['d']),ice=d,q=s['q'],m=s['m']))
    return T
def stack(T,key='Q'):
    x=np.array([r[key] for r in T]); e=np.array([r['E'+key] if key=='Q' else r['E'] for r in T]); w=1/e**2; return (x*w).sum()/w.sum(),1/np.sqrt(w.sum()),w/w.sum()
def wrongstack(T):
    """same weighted average at wrong wavelengths: the honest noise of the stack"""
    g=T[0]['gas']; off=np.arange(-.4,.401,.02); off=off[(abs(off)>HALF[g]*1.8)]; V=[]
    c=np.array([r['EQ']/r['E'] for r in T]); w=1/np.array([r['EQ'] for r in T])**2
    for o in off:
        l=L0[g]+o
        if not mask(np.array([l]),g,'PRISM')[0]: continue
        x=np.array([r['m'][i]*k if abs(r['q'][i:=np.argmin(abs(r['q']-l))]-l)<.006 else np.nan for r,k in zip(T,c)]); j=np.isfinite(x)
        if j.sum()>.7*len(x): V.append((x[j]*w[j]).sum()/w[j].sum())
    return np.array(V)
def groups(T):
    a=[r for r in T if r['r']<25]; b=[r for r in T if r['r']>=25]; d=np.array([r['ice'] for r in b]); q=np.nanpercentile(d,[33.3,66.7]) if len(b)>5 else [0,0]
    return {'a all <25 au':a,'a1 <15 au':[r for r in T if r['r']<15],'a2 15-25 au':[r for r in T if 15<=r['r']<25],'b all >=25 au':b,'b least CO2 ice':[r for r in b if r['ice']<q[0]],'b middle CO2 ice':[r for r in b if q[0]<=r['ice']<q[1]],'b most CO2 ice':[r for r in b if r['ice']>=q[1]],'(all, report only)':T}
if __name__=='__main__':
    T=table(load(sys.argv[1])); C=[k for k in T[0] if k not in('q','m')]
    with open('results/objects.csv','w',newline='') as f: w=csv.writer(f); w.writerow(C); [w.writerow([(f'{r[c]:.4g}' if isinstance(r[c],float) else r[c]) for c in C]) for r in sorted(T,key=lambda r:(r['gas'],r['r']))]
    print(len({(r['t']) for r in T}),'objects')
    for g in L0:
        t=[r for r in T if r['gas']==g]; z=np.array([r['sn'] for r in t]); print(f"\n{g}: n {len(z)}, strengths median {np.median(z):.2f} sd {z.std():.2f}; >3.5: {(z>3.5).sum()}, <-3.5: {(z<-3.5).sum()}; largest at wrong places: max {max(r['maxw'] for r in t):.1f} min {min(r['minw'] for r in t):.1f}")
        for r in sorted(t,key=lambda r:-r['sn'])[:7]+sorted(t,key=lambda r:r['sn'])[:3]: print(f"   {r['t']:12s}{r['grat']} r {r['r']:.1f} strength {r['sn']:5.1f} pos {r['npos']}/{r['n']} peak {r['peak']:+.3f} Q {r['Q']:.1e}+-{r['EQ']:.1e} ice {r['ice']:.2f} wrong {r['minw']:.1f}..{r['maxw']:.1f}")
        t=[r for r in t if r['grat']=='PRISM']
        for n,x in groups(t).items():
            if len(x)<2: continue
            q,e,w=stack(x); W=wrongstack(x); s=max(e,1.4826*np.median(abs(W-np.median(W))),W.std()) if len(W)>4 else e; b=np.median(W) if len(W) else 0
            dr=[(stack(x[:i]+x[i+1:])[0]-b)/s for i in range(len(x))]; print(f"  STACK {n:20s} n {len(x):2d} Q {q-b:.2e} +- {s:.1e} (formal {e:.1e}) strength {(q-b)/s:5.1f}  drop-one {min(dr):.1f}..{max(dr):.1f}  heaviest {x[int(w.argmax())]['t']} {w.max():.2f}  median r {np.median([r['r'] for r in x]):.0f}")
