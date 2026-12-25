import sys,pickle,numpy as np; from shape import mof,mom,sel,bg,rr,PS; from judge0 import test
day='2009-06-24'; P0=(526.6,451.0); O=pickle.load(open(f'stack_{day}.pkl','rb')); K={b:pickle.load(open(f'sky_{day}_{b}.pkl','rb')) for b in ('J','H2O','CH4')}
def basis(x,y,o): x,y=(np.asarray(x)-512)/512,(np.asarray(y)-512)/512; B=[np.ones_like(x),x,y]+([x*x,x*y,y*y] if o==2 else []); return np.stack(B,-1)
def run(name,fn=mof,order=2,half=None,bands=('J','H2O','CH4'),nf=60):
    tm=np.median(np.concatenate([O[(b,'NT33')]['t'] for b in K])); d={};C={};gain={};off={};Z={}
    for b in bands:
        def av(o,cube='cube'):
            t=np.array(o['t']); k=np.ones(len(t),bool) if half is None else (t<tm)==(half==1); return o[cube][k].mean(0)
        st=sel(O,b); X=np.array([s[1] for s in st]); Y=np.array([s[2] for s in st]); M=[bg(av(O[(b,s[0])])) for s in st]; V=np.array([fn(m) for m in M])
        def model(V,k,x0,y0):
            k=k.copy(); B=basis(X,Y,order)
            for _ in range(4): c=np.linalg.lstsq(B[k],V[k],rcond=None)[0]; r=V-B@c; s=1.48*np.median(abs(r[k]),0)*np.sqrt(k.sum()/max(k.sum()-B.shape[1],1)); k=k&(abs(r)<3.5*s+1e-9).all(1)
            return basis(x0,y0,order)@c
        m=bg(av(O[(b,'NT33')])); F=m[rr<5].sum(); d[b]=fn(m)-model(V,np.ones(len(X),bool),*P0); cen=np.where((abs(X-512)<330)&(abs(Y-512)<330))[0]; sk=K[b]; z=[]
        for j in range(min(nf,len(sk['sky']))):
            i=cen[j%len(cen)]; k=np.arange(len(X))!=i; s=bg(av(dict(t=sk['t'],cube=sk['sky'][j]))); z.append(fn(M[i]/M[i][rr<5].sum()*F+s)-model(V,k,X[i],Y[i]))
        z=np.array(z); g=np.isfinite(z).all(1); mz=np.median(z[g],0); g&=(abs(z-mz)<5*1.48*np.nanmedian(abs(z-mz),0)).all(1); off[b]=z[g].mean(0); C[b]=np.cov(z[g].T); Z[b]=z; gain[b]=.82 if fn is mof else 1.
    A,s,pa=test({b:d[b]-off[b] for b in bands},C,gain); n=min(len(Z[b]) for b in bands); f=[]
    rng=np.random.default_rng(0)
    for _ in range(400): f.append(test({b:Z[b][rng.integers(len(Z[b]))]-off[b] for b in bands},C,gain)[1])
    f=np.array(f); f=f[np.isfinite(f)]; pas=(pa-90)%180   # angle from +x (west), turned to degrees east of north
    print('%-26s stretch %.4f  %.1f sigma  PA %3d deg E of N | fakes without moon at least as large: %d of %d'%(name,A,s,pas,(f>=s).sum(),len(f)),flush=True)
J=dict(all=[('all',{}),('straight-line star model',dict(order=1)),('second method (moments)',dict(fn=mom))],half=[('first half',dict(half=1)),('second half',dict(half=2))],band=[(b+' only',dict(bands=(b,))) for b in ('J','H2O','CH4')]+[('without '+b,dict(bands=tuple(x for x in ('J','H2O','CH4') if x!=b))) for b in ('J','H2O','CH4')])
for n,k in J[sys.argv[1]]: run(n,**k)
