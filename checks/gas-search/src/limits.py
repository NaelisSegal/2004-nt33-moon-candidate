"""planted halos: how much comes back, and how often the rules (both level treatments) are passed, at several sizes.
Halos were really planted at 6 x noise; other sizes are scaled from that run (the fit is close to linear)."""
import sys,copy; sys.path.insert(0,'src'); import comb; from stack import *
B={r['f']:r for r in pickle.load(open('results/series_'+(sys.argv[1] if len(sys.argv)>1 else 's1')+'.pkl','rb')) if 'err' not in r}; P=[r for r in pickle.load(open('results/plant_'+(sys.argv[2] if len(sys.argv)>2 else 'p6')+'.pkl','rb')) if 'err' not in r and r['t'] not in EXCL and r['f'] in B]
o={}
for r in P: o.setdefault(r['t'],[]).append(r)
def mk(rs,g,k):
    out=[]
    for r in rs:
        b=B[r['f']]; q,A0=b['o'][g]; q1,A1=r['o'][g]; assert np.allclose(q,q1); A=A0.copy(); A[:,0]=A0[:,0]+(A1[:,0]-A0[:,0])*k/6
        out.append(dict(f=b['f'],t=b['t'],grat=b['grat'],w=b['w'],spec=b['spec']+k/6*r['E'][g]*110*band(b['w'],g,L0[g],b['grat']),o={g:(q,A)}))
    return out
def ok(s,g,lim): e=s['each'][np.isfinite(s['each'])]; n=len(e); return s['sn']>=lim and (e>0).sum()>=(3 if n>=4 else n) and n>=2 and abs(s['peak'])<=TOL[g]
if __name__=='__main__':
    for g in L0:
        for k in (0,6,8,10,12,15):
            res=[];f=[]
            for t,rs in o.items():
                x=[]
                for v in '13':
                    comb.VER=v; s=comb.combine(mk(rs,g,k),g); 
                    if s is None: break
                    x.append(s)
                    if k: s0=comb.combine(mk(rs,g,0),g); f.append((s['A']-s0['A'])/(k/6*rs[0]['E'][g]))
                if len(x)==2: res.append((all(ok(s,g,5) for s in x),all(ok(s,g,3.5) for s in x)))
            res=np.array(res); print(g,f'planted {k} x noise: {len(res)} objects, candidate {res[:,0].mean():.0%}, look closer or better {res[:,1].mean():.0%}',f'share back {np.median(f):.2f}' if f else '')
