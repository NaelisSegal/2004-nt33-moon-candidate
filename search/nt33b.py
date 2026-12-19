import v2; v2.B[:]=[(2.9,3.2),(3.2,3.5),(3.5,3.8),(3.8,4.1),(4.3,4.6),(4.6,5.0)]
import inspect,v2s; src=inspect.getsource(v2.prep1).replace("'cache/'","'cache_g/'"); exec(src,v2.__dict__); v2.frame.__globals__['prep1']=v2.prep1
from v2s import *; import re
def grp(p): return sorted(glob.glob(p))
fs=[l.strip() for l in open('files_4627.txt')]; g=collections.defaultdict(list)
for f in fs: g[f[:13]].append('data/'+f)
O={'NT33':grp('data/jw04627002001_*nrs1_s3d.fits'),**g}; NT='NT33'
def build2(refs,b,old=None,s=.04):
    L=[pts(*r,b) for r in refs]; P=np.vstack([l[0] for l in L]);V=np.concatenate([l[1] for l in L]);Z=np.vstack([l[2] for l in L]); T=cKDTree(P); Bz=basis(Z[:,0],Z[:,1],False); V=V-kev(spl(old),P[:,0],P[:,1],0.,Bz) if old is not None else V; K=np.zeros((5,NK*NK))
    d,i=T.query(KG,k=min(40,len(P))); ss=np.where(Krr<.62,s,.08)[:,None]; w0=np.exp(-d**2/2/ss**2)+1e-9; w=w0.copy(); v=V[i]
    for _ in range(4): mu=(w*v).sum(1)/w.sum(1); r=abs(v-mu[:,None]); sc=1.4826*np.median(r,1)[:,None]+1e-9; w=w0*(r<4*sc)+1e-12
    K[0]=(w*v).sum(1)/w.sum(1); K=K.reshape(5,NK,NK); return K if old is None else old+K
def lib(names,L,S,it=5):
    K=[None]*NB
    for _ in range(it):
        K=[build2([(L[t],S[t][0][:2],S[t][1],S[t][2]) for t in names],b,K[b]) for b in range(NB)]; KS=[spl(k) for k in K]
        for t in names: S[t]=list(fitobj(L[t],KS,S[t][0][:2]))
    return KS
def two(fr,KS,c0,x0,bs=range(NB),frs=None,st=None):
    frs=range(len(fr)) if frs is None else frs
    def res(p,full=False):
        R=[];F=[]
        for i in frs:
            o=fr[i]
            for b in bs:
                q=(np.hypot(o.X-c0[0],o.Y-c0[1])<.65)&np.isfinite(o.im[b]); Bs=basis(np.array(0.),np.array(0.),False); a=kev(KS[b],o.X[q]-p[0],o.Y[q]-p[1],o.pa,Bs); e=kev(KS[b],o.X[q]-p[0]-p[2],o.Y[q]-p[1]-p[3],o.pa,Bs); A=np.c_[a,e,np.ones(len(a))]; z=np.linalg.lstsq(A,o.im[b][q],rcond=None)[0]; z1=np.linalg.lstsq(A[:,[0,2]],o.im[b][q],rcond=None)[0]; r=(A@z-o.im[b][q])/z[0]; F.append((z[1]/z[0],np.sum(r**2),np.sum(((A[:,[0,2]]@z1-o.im[b][q])/z1[0])**2))); R.append(np.arctan(r/.03)*.03)
        return np.array(F) if full else np.concatenate(R)
    r=least_squares(lambda z:res(z-10),(np.r_[c0,x0] if st is None else st)+10,diff_step=2e-4,x_scale=.03,max_nfev=30); p=r.x-10; return p,res(p,True),r.cost
L={t:[frame(f) for f in O[t]] for t in O}; S={}
for t in O:
    c=lock(L[t]); S[t]=[c,np.array([[np.nanmax(np.where(np.hypot(o.X-c[0],o.Y-c[1])<.12,o.im[b],np.nan)) for b in range(NB)] for o in L[t]]),np.array([[np.nanmedian(o.im[b]) for b in range(NB)] for o in L[t]]),1.]; h=[fits.getheader(f,1) for f in O[t]]; print(t,len(O[t]),'frames',L[t][0].date,'position',np.round(c,2),'sky motion %.1f"'%(3600*np.hypot(h[-1]['MT_RA']-h[0]['MT_RA'],h[-1]['MT_DEC']-h[0]['MT_DEC'])),'peaks',np.round(S[t][1].mean(0),2))
for t in O:
    names=[u for u in O if u not in (t,NT)]; KS=lib(names,L,{u:list(S[u]) for u in names}); best=None
    c=fitobj(L[t],KS,S[t][0],jit=False)[0][:2]; T=[]
    for r in (.2,.3,.45):
        for a in np.arange(0,2*np.pi,np.pi/4):
            p,F,co=two(L[t],KS,c,np.array([r*np.cos(a),r*np.sin(a)]))
            if np.median(F[:,0])>0 and .12<np.hypot(*p[2:])<.7: T.append((co,p,F))
    T.sort(key=lambda z:z[0]); co,p,F=T[0]; n=len(L[t]); G=F.reshape(n,NB,3)
    print(f"{t}: best extra source at {p[2]:+.3f} {p[3]:+.3f} = {np.hypot(*p[2:]):.3f}\" ratio {np.median(G[...,0]):.4f}; misfit {G[...,1].sum()/G[...,2].sum():.2f} of one-body; by band {np.round(np.median(G[...,0],0),3).tolist()} by frame {np.round(np.median(G[...,0],1),3).tolist()}; places by frame {[tuple(np.round(two(L[t],KS,c,p[2:],frs=[i],st=p)[0][2:],2).tolist()) for i in range(n)]}")
