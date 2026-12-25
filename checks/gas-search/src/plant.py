"""plant fake halos in ordinary objects (all of them), with a blur NOT taken from the object (plain round Gaussian, 0.19" wide), then run the same search.
usage: plant.py tag strength   (strength in units of that object's own noise from the real run). Planted gas adds to whatever is there."""
import sys; sys.path.insert(0,'src'); from series import *; import comb
from scipy.ndimage import gaussian_filter
def Hround(c):
    n=31; f=5; px=c.px/f; N=n*f; Y,X=np.mgrid[-N:N+1,-N:N+1]*px; R=1/np.maximum(np.hypot(X,Y),px*.28); R=gaussian_filter(R,.19/2.355/px)
    from scipy.ndimage import map_coordinates
    out=np.zeros(len(c.r))
    for a in (np.arange(f)-f//2)*px:
        for b in (np.arange(f)-f//2)*px: out+=map_coordinates(R,[(c.dy+a)/px+N,(c.dx+b)/px+N],order=1)/f**2
    return out
def JP(a):
    f,t,E=a
    try:
        o={}
        for g in L0:
            c=Cube(f); c.s=c.s+E[g]*band(c.w,g,L0[g],c.grat)[:,None]*Hround(c); q=grid(g,c.grat)
            o[g]=(q,np.array([m if (m:=meas(c,g,l)) else (np.nan,np.nan) for l in q]))
        return dict(f=f,t=t,grat=c.grat,o=o,E=E)
    except Exception as e: return dict(f=f,t=t,err=repr(e))
if __name__=='__main__':
    tag,src,k=sys.argv[1],sys.argv[2],float(sys.argv[3]); G=json.load(open('results/geom.json')); R=pickle.load(open(f'results/series_{src}.pkl','rb')); o={}
    for r in R:
        if 'err' not in r and r['grat']==os.environ.get('GR','PRISM'): o.setdefault(r['t'],[]).append(r)
    T=sorted(o)[::3] if len(o)>12 else sorted(o); L=[]
    for t in T:
        E={g:(k*s['E'] if (s:=comb.combine(o[t],g)) else 0.) for g in L0}; L+=[(r['f'],t,E) for r in o[t]]
    with ProcessPoolExecutor(2) as ex: P=list(ex.map(JP,L,chunksize=2))
    pickle.dump(P,open(f'results/plant_{tag}.pkl','wb')); print(len(T),'objects',[r['err'] for r in P if 'err' in r][:3])
