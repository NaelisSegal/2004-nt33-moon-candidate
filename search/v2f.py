from v2s import *
M=[(x,y) for y in range(-3,4) for x in range(-3,4)]
class Search:
    """everything that depends only on geometry is computed once, so fake partners are cheap to test"""
    def __init__(s,fr,KS,fit,modes=None):
        s.fr,s.K=fr,KS; p,s.A,s.G,s.q=fit; s.c=p[:2]; n=len(fr); s.j=np.array(p[2:]).reshape(n,2) if len(p)>2 else np.zeros((n,2)); s.T=[]; s.prim=[]
        for i,o in enumerate(fr):
            c=s.c+s.j[i]; x0=np.rint((c[0]+GX-o.ox)/PX).astype(int).ravel(); y0=np.rint((c[1]+GY-o.oy)/PX).astype(int).ravel(); ny,nx=o.im.shape[1:]
            ix=np.array([x0+m[0] for m in M]).T; iy=np.array([y0+m[1] for m in M]).T; inb=(ix>=0)&(ix<nx)&(iy>=0)&(iy<ny); ix=np.clip(ix,0,nx-1);iy=np.clip(iy,0,ny-1); dx=ix*PX+o.ox-c[0]-GX.ravel()[:,None]; dy=iy*PX+o.oy-c[1]-GY.ravel()[:,None]; pu,pv=phase(o,(c[0]+GX.ravel(),c[1]+GY.ravel())); Bs=basis(pu,pv,True)[:,None,:]; use=inb&(np.hypot(dx,dy)<.24); idx=iy*nx+ix; tb=[];pb=[]
            for b in range(NB):
                ok=np.isfinite(o.im[b]).ravel(); g=use&ok[idx]; P=np.where(g,kev(KS[b],dx,dy,o.pa,Bs),0); cnt=g.sum(1); P-=np.where(g,(P.sum(1)/np.maximum(cnt,1))[:,None],0)
                B0=basis(*[np.array(v) for v in phase(o,c)],True); X=(o.X-c[0]).ravel();Y=(o.Y-c[1]).ravel(); near=(np.hypot(X,Y)<1.)&ok; h=.01; m0=kev(KS[b],X,Y,o.pa,B0); mx=(kev(KS[b],X+h,Y,o.pa,B0)-kev(KS[b],X-h,Y,o.pa,B0))/2/h; my=(kev(KS[b],X,Y+h,o.pa,B0)-kev(KS[b],X,Y-h,o.pa,B0))/2/h
                Q=np.stack([m0,mx,my,np.ones_like(m0)],1)
                if modes is not None: uu,vv=rot(X,Y,o.pa); Q=np.c_[Q,np.array([map_coordinates(z,[(vv+2.6)/GS,(uu+2.6)/GS],order=1,cval=0) for z in modes[b]]).T]
                Q=Q*near[:,None]; q,_=np.linalg.qr(Q); QT=np.einsum('pk,pkj->pj',P,q[idx]); nn=(P**2).sum(1)-(QT**2).sum(1); good=(cnt>=15)&(nn>.25*(P**2).sum(1)); tb.append((P,idx,q,nn,good,ok)); pb.append(m0)
            s.T.append(tb); s.prim.append(pb)
    def amps(s,im,extra=()):
        """partner brightness at every place, per frame and band. extra = list of already found sources to fit out"""
        n=len(s.fr); R=np.full((n,NB,GX.size),np.nan)
        for i in range(n):
            for b in range(NB):
                P,idx,q,nn,good,ok=s.T[i][b]; d=np.where(ok,np.nan_to_num(im[i][b].ravel()-s.G[i,b]-s.A[i,b]*s.prim[i][b]),0)
                if extra:
                    o=s.fr[i]; c=s.c+s.j[i]; E=[]
                    for e in extra:
                        Bs=basis(*[np.array(v) for v in phase(o,c+np.array(e))],True); X=(o.X-c[0]-e[0]).ravel();Y=(o.Y-c[1]-e[1]).ravel(); h=.01; w=(np.hypot(X,Y)<.8)&ok; f=lambda a,b_:kev(s.K[b],X+a,Y+b_,o.pa,Bs)*w; E+=[f(0,0),(f(h,0)-f(-h,0))/2/h,(f(0,h)-f(0,-h))/2/h]
                    qq,_=np.linalg.qr(np.c_[q,np.array(E).T]); 
                else: qq=q
                d=d-qq@(qq.T@d); QT=np.einsum('pk,pkj->pj',P,qq[idx]) if extra else None; N=(P**2).sum(1)-(QT**2).sum(1) if extra else nn; a=(P*d[idx]).sum(1)/np.maximum(N,1e-9); R[i,b]=np.where(good&(N>.2*(P**2).sum(1)),a,np.nan)
        return R
    def maps(s,R,bands=range(NB)):
        """contrast relative to the object, assuming similar colour; noise from places at the same distance"""
        n=len(s.fr); r=RR.ravel(); C=np.full((n,r.size),np.nan); V=C.copy()
        for i in range(n):
            num=0;den=0
            for b in bands:
                sg=ring(R[i,b],r); w=1/sg**2; a=s.A[i,b]; t=np.where(np.isfinite(R[i,b]),R[i,b],0); g=np.isfinite(R[i,b])&np.isfinite(w); num=num+np.where(g,w*a*t,0); den=den+np.where(g,w*a*a,0)
            C[i]=np.where(den>0,num/np.maximum(den,1e-30),np.nan); V[i]=ring(C[i],r)
        g=np.isfinite(C)&np.isfinite(V); w=np.where(g,1/V**2,0); k=g.sum(0); st=np.where(k>=min(3,n),(w*np.where(g,C,0)).sum(0)/np.maximum(w.sum(0),1e-30),np.nan); sg=np.maximum(ring(st,r),1/np.sqrt(np.maximum(w.sum(0),1e-30))*.8); return C,V,st,sg
RBIN=np.arange(0,3.8,.05); _bin=np.digitize(RR.ravel(),RBIN)-1
def ring(x,r):
    out=np.full(x.shape,np.nan); z=np.full(len(RBIN),np.nan)
    for k in range(3,len(RBIN)-1):
        q=x[(_bin>=k-2)&(_bin<=k+2)]; q=q[np.isfinite(q)]
        if len(q)>40: z[k]=1.4826*np.median(abs(q-np.median(q)))
    out=z[_bin]; return out
def check(C,V,i):
    f=np.isfinite(C[:,i])&np.isfinite(V[:,i]); c,v=C[f,i],V[f,i]; n=len(c)
    if n<2: return 0,99.,n
    e=np.hypot(v,.15*abs(np.median(c))); mu=np.sum(c/e**2)/np.sum(1/e**2); return int((c>2*v).sum()),float(np.sum(((c-mu)/e)**2)/(n-1)),n
def pointlike(st,k):
    m=st.reshape(GX.shape); y,x=divmod(k,GX.shape[1]); d=np.hypot(GX-gg[x],GY-gg[y]); q=(abs(d-.2)<.03)&np.isfinite(m); return q.sum()<15 or np.mean(m[q])<.4*st[k]
def find(S,im,sign=1,thr=5.,rmin=.25,nmax=4,shift=None,verbose=False):
    ex=[];out=[]; r=RR.ravel()
    for _ in range(nmax):
        R=sign*S.amps(im,ex); C,V,st,sg=S.maps(R) if shift is None else shift(S,R); sn=np.where(r>=rmin,st/sg,np.nan)
        for e in ex: sn[np.hypot(GX.ravel()-e[0],GY.ravel()-e[1])<.2]=np.nan
        res=None
        for k in np.argsort(-np.nan_to_num(sn,nan=-9))[:400]:
            if sn[k]<thr: break
            hit,chi,n=check(C,V,k)
            if hit>=(3 if n>=4 else n) and n==len(S.fr) and chi<3 and pointlike(st,k): res=k; break
        if res is None: break
        k=res; _,_,s1,g1=S.maps(R,range(0,3)); _,_,s2,g2=S.maps(R,range(3,NB)); hit,chi,n=check(C,V,k); col=(float(s1[k]/g1[k]),float(s2[k]/g2[k])); x,y=GX.ravel()[k],GY.ravel()[k]
        out.append(dict(x=float(x),y=float(y),r=float(np.hypot(x,y)),sn=float(sn[k]),dm=float(-2.5*np.log10(max(st[k],1e-9))),per=np.round(C[:,k]/V[:,k],1).tolist(),chi=chi,col=col,ok=min(col)>2,n=n)); ex.append((x,y))
        if shift is not None or sign<0: break
    return out
