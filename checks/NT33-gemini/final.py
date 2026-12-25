import sys; from stack import *; from shape import mof,sel,bg,rr; from scipy.ndimage import shift as SH
day=sys.argv[1]; O=pickle.load(open(f'stack_{day}.pkl','rb')); R,q=mk(day); rng=np.random.default_rng(3); BANDS=('J','H2O','CH4')
def basis(x,y): x,y=(np.asarray(x)-512)/512,(np.asarray(y)-512)/512; return np.stack([np.ones_like(x),x,y,x*x,x*y,y*y],-1)
def model(X,Y,V,x0,y0):
    B=basis(X,Y); k=np.ones(len(X),bool)
    for _ in range(4): c=np.linalg.lstsq(B[k],V[k],rcond=None)[0]; r=V-B@c; s=1.48*np.median(abs(r[k]),0)*np.sqrt(k.sum()/max(k.sum()-6,1)); k=(abs(r)<3.5*s+1e-9).all(1)
    return basis(x0,y0)@c
E={}; 
for b in BANDS:
    S=[r for r in R if r['band']==b and r['she'].max()<.3]; st=sel(O,b); X=np.array([s[1] for s in st]); Y=np.array([s[2] for s in st]); V=np.array([mof(O[(b,s[0])]['cube'].mean(0)) for s in st]); o=O[(b,'NT33')]; F=bg(o['cube'].mean(0))[rr<5].sum()
    sky=[]
    while len(sky)<40:
        x,y=rng.uniform(80,944,2)
        if min(np.hypot(q[:,0]-x,q[:,1]-y))<35: continue
        C=[cut(r,x,y,move=True) for r in S]; C=[c for c in C if c is not None]
        if len(C)<.8*len(S): continue
        m=bg(np.mean(C,0)); 
        if G(m,1)[rr<9].max()>4.5*1.48*np.median(abs(G(m,1)[rr>9])): continue
        sky.append(m)
    d=mof(o['cube'].mean(0))-model(X,Y,V,*POS[day]); cen=np.where((abs(X-512)<330)&(abs(Y-512)<330))[0]
    def fake(i,sk,dd=0,pa=0,f=.12):
        z=bg(O[(b,st[i][0])]['cube'].mean(0)); z=z/z[rr<5].sum()
        if dd: a=np.radians(pa); z=(z+f*SH(z,(dd/PS*np.sin(a),dd/PS*np.cos(a)),order=3))/(1+f)
        k=np.arange(len(X))!=i; return mof(z*F+sk)-model(X[k],Y[k],V[k],X[i],Y[i])
    E[b]=dict(d=d,F=F,n=len(st),cen=len(cen),fake={dd:[fake(cen[j%len(cen)],sky[j],dd,45*(j%8)) for j in range(40)] for dd in (0,.15,.2,.25,.3)})
pickle.dump(E,open(f'final_{day}.pkl','wb')); print(day,{b:(E[b]['n'],E[b]['cen']) for b in BANDS})
