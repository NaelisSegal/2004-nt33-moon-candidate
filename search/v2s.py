from v2 import *; from scipy.ndimage import spline_filter
def spl(K): return np.array([spline_filter(k,order=3) for k in K])
KH=.025; KR=2.2; kn=np.arange(-KR,KR+1e-9,KH); NK=len(kn); KG=np.array(np.meshgrid(kn,kn)).reshape(2,-1).T; Krr=np.hypot(*KG.T); INN=np.where(Krr<.62)[0]; OUT=np.where(Krr>=.62)[0]
def basis(pu,pv,use): z=np.zeros_like(pu); o=z+1; t=2*np.pi; return np.stack([o]+([np.cos(t*pu),np.sin(t*pu),np.cos(t*pv),np.sin(t*pv)] if use else [z]*4),-1)
def pts(fr,c,amp,bg,b):
    P=[];V=[];Z=[]
    for i,o in enumerate(fr):
        u,v=rot(o.X-c[0],o.Y-c[1],o.pa); g=np.isfinite(o.im[b])&(abs(u)<KR)&(abs(v)<KR); P.append(np.c_[u[g],v[g]]); V.append((o.im[b][g]-bg[i,b])/amp[i,b]); pu,pv=phase(o,c); Z.append(np.tile([pu,pv],(g.sum(),1)))
    return np.vstack(P),np.concatenate(V),np.vstack(Z)
def build(refs,b,use=True,old=None):
    L=[pts(*r,b) for r in refs]; P=np.vstack([l[0] for l in L]);V=np.concatenate([l[1] for l in L]);Z=np.vstack([l[2] for l in L]); T=cKDTree(P); K=np.zeros((5,NK*NK)); Bz=basis(Z[:,0],Z[:,1],use)
    if old is not None: V=V-kev(spl(old),P[:,0],P[:,1],0.,Bz)
    for idx,s,k in ((INN,.028,min(160,len(P))),(OUT,.07,min(90,len(P)))):
        d,i=T.query(KG[idx],k=k); w0=np.exp(-d**2/2/s**2)+1e-9; v=V[i]; w=w0.copy()
        for _ in range(4): mu=(w*v).sum(1)/w.sum(1); r=abs(v-mu[:,None]); sc=1.4826*np.median(r,1)[:,None]+1e-9; w=w0*(r<(4 if s<.05 else 3)*sc)+1e-12
        K[0,idx]=(w*v).sum(1)/w.sum(1)
        if s<.05 and use:
            X=np.concatenate([Bz[i],((P[i]-KG[idx][:,None])/s)],-1); w=w0.copy()  # phase terms plus local slope
            for _ in range(4):
                A=np.einsum('nki,nk,nkj->nij',X,w,X)+np.eye(7)*(.02*w.sum(1))[:,None,None]*np.array([0,1,1,1,1,.2,.2]); y=np.einsum('nki,nk,nk->ni',X,w,v); q=np.linalg.solve(A+1e-12*np.eye(7),y[...,None])[...,0]; r=abs(v-np.einsum('nki,ni->nk',X,q)); sc=1.4826*np.median(r,1)[:,None]+1e-9; w=w0*(r<4*sc)+1e-12
            K[:,idx]=q[:,:5].T
    K=K.reshape(5,NK,NK); return K if old is None else old+K
def kev(K,dx,dy,pa,Bs): # Bs broadcast (...,5)
    u,v=rot(dx,dy,pa); P=[(v+KR)/KH,(u+KR)/KH]; return sum(Bs[...,t]*map_coordinates(K[t],P,order=3,prefilter=False,cval=0) for t in range(5))
def fitobj(fr,K,c,rmax=.6,jit=True):
    """shared position, free brightness and background per frame and band"""
    Q=[(np.hypot(o.X-c[0],o.Y-c[1])<rmax) for o in fr]
    def run(p,full=False):
        R=[];A=np.zeros((len(fr),NB));G=A.copy()
        for i,o in enumerate(fr):
            cc=p[:2]+(p[2+2*i:4+2*i] if jit else 0); Bs=basis(*[np.array(x) for x in phase(o,cc)],True)
            for b in range(NB):
                q=Q[i]&np.isfinite(o.im[b]); m=kev(K[b],o.X[q]-cc[0],o.Y[q]-cc[1],o.pa,Bs); d=o.im[b][q]; M=np.c_[m,np.ones(len(m))]; s=np.linalg.lstsq(M,d,rcond=None)[0]; A[i,b],G[i,b]=s; r=np.zeros(Q[i].sum()); r[:len(d)]=(M@s-d)/(abs(s[0])+1e-9); R.append(np.arctan(r/.03)*.03)
        if jit: R.append(np.ravel(p[2:])*.3)
        return (A,G,R) if full else np.concatenate(R)
    p0=np.r_[c,np.zeros(2*len(fr))] if jit else np.array(c); r=least_squares(lambda z:run((z-10)),p0+10,diff_step=2e-4,x_scale=.03,max_nfev=15); x=r.x-10; A,G,R=run(x,True); return x,A,G,float(np.sqrt(np.mean(np.concatenate(R[:len(fr)*NB])**2)))
def library(O,names,rounds=3,use=True,ex=None):
    """iteratively fit every reference object and the glare model"""
    L={t:[frame(f) for f in O[t]] for t in names}; S={}; K=[None]*NB
    for t in names:
        c=lock(L[t]); A=np.array([[np.nanmax(np.where(np.hypot(o.X-c[0],o.Y-c[1])<.12,o.im[b],np.nan)) for b in range(NB)] for o in L[t]]); G=np.array([[np.nanmedian(o.im[b]) for b in range(NB)] for o in L[t]]); S[t]=[c,A,G,1.]
    good=[t for t in names if t not in (ex or [])]
    for it in range(rounds):
        refs=[(L[t],S[t][0][:2],S[t][1],S[t][2]) for t in good]
        with ProcessPoolExecutor(NB) as X: K=list(X.map(build,[refs]*NB,range(NB),[use]*NB,K))
        with ProcessPoolExecutor(6) as X: KS=[spl(k) for k in K]; R=list(X.map(fitobj,[L[t] for t in names],[KS]*len(names),[S[t][0][:2] for t in names]))
        for t,r in zip(names,R): S[t]=list(r)
        q=np.array([S[t][3] for t in names]); med=np.median(q); good=[t for t in names if t not in (ex or []) and S[t][3]<1.6*med and np.median(S[t][1][:,1:5])>0]
        print(f'round {it+1}: median misfit {med:.4f}, references kept {len(good)} of {len(names)}',flush=True)
    return L,S,K,good
if __name__=='__main__':
    O=objects(); nm=[t for t in O if len(O[t])>=2]; print(len(nm),'objects ready')
    for use in (False,True):
        L,S,K,good=library(O,nm,6,use,['Lempo','MorsSomnus','QY297','Gonggong']); print('phase terms',use,{t:round(S[t][3],4) for t in DEV},flush=True)
    pickle.dump((S,good),open('out/v2lib.pkl','wb'))
