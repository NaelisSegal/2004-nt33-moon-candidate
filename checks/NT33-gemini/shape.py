"""shape of NT33 against stars: weighted moments with a fixed round window (method 1) and an elliptical Moffat fit (method 2)"""
import pickle,numpy as np,sys; from scipy.optimize import least_squares
PS=.1171; yy,xx=np.mgrid[-20:21,-20:21].astype(float); rr=np.hypot(xx,yy)
def bg(m): z=m[(rr>11)&(rr<19)]; z=z[abs(z-np.median(z))<3*1.48*np.median(abs(z-np.median(z)))]; return m-np.median(z)
def mom(m,sw=2.6):
    m=bg(m); x=y=0.
    for _ in range(25):
        w=np.exp(-((xx-x)**2+(yy-y)**2)/2/sw**2)*(rr<9); s=(m*w).sum(); a,b=(m*w*(xx-x)).sum()/s,(m*w*(yy-y)).sum()/s; x+=2*a*.8; y+=2*b*.8
        if abs(a)+abs(b)<1e-4: break
    w=np.exp(-((xx-x)**2+(yy-y)**2)/2/sw**2)*(rr<9); s=(m*w).sum(); Q=lambda A,B:(m*w*A*B).sum()/s; a,b,c=Q(xx-x,xx-x),Q(yy-y,yy-y),Q(xx-x,yy-y)
    M=np.linalg.inv(np.linalg.inv([[a,c],[c,b]])-np.eye(2)/sw**2) if np.linalg.eigvalsh([[a,c],[c,b]]).min()>0 else np.full((2,2),np.nan)
    return np.array([M[0,0],M[1,1],M[0,1]])*PS**2
def mof(m):
    m=bg(m); k=rr<8; X,Y,Z=xx[k],yy[k],m[k]
    def f(p): dx,dy=X-p[1],Y-p[2]; A,B,C=p[3],p[4],p[5]; u=(B*dx*dx+A*dy*dy-2*C*dx*dy)/max(A*B-C*C,1e-6); return p[0]*(1+np.clip(u,0,None)/5)**-3-Z
    q=least_squares(f,[Z.max(),0,0,3,3,0],x_scale=[Z.max(),1,1,1,1,1]).x; return q[3:6]*PS**2
def sel(O,b):
    S=[]
    for (bb,n),o in O.items():
        if bb!=b or n=='NT33': continue
        m=bg(o['cube'].mean(0)); f=m[rr<5].sum(); pk=o['cube'].max(); ns=np.median(o['noise'])/np.sqrt(len(o['cube']))
        if f<2500 or pk>12000 or np.hypot(*(np.array(np.unravel_index(np.where(rr<7,m,-9e9).argmax(),m.shape))-20))>1.5: continue
        far=m[(rr>8)&(rr<13)].max()
        if far>.12*m[rr<2].max()+6*ns: continue
        v=mom(m); S.append((n,o['x'],o['y'],f,v))
    v=np.array([s[4] for s in S]); t=v[:,0]+v[:,1]; md=np.median(t); mad=1.48*np.median(abs(t-md)); return [s for s,a in zip(S,t) if abs(a-md)<max(3*mad,.1*md)]
if __name__=='__main__':
    for day in ('2009-06-24','2009-08-06'):
        O=pickle.load(open(f'stack_{day}.pkl','rb')); print('==',day)
        for b in ('J','H2O','CH4'):
            S=sel(O,b); o=O[(b,'NT33')]; 
            for nm,fn in (('moments',mom),('moffat',mof)):
                V=np.array([fn(O[(b,s[0])]['cube'].mean(0)) for s in S]); m=np.median(V,0); sd=1.48*np.median(abs(V-m),0); a=fn(o['cube'].mean(0)); rng=np.random.default_rng(1); n=len(o['cube']); B=np.array([fn(o['cube'][rng.integers(0,n,n)].mean(0)) for _ in range(60 if nm=='moments' else 25)]); e=1.48*np.nanmedian(abs(B-np.nanmedian(B,0)),0); print(b,nm,'stars',len(S),'star shape',m.round(4),'star scatter',sd.round(4),'NT33',a.round(4),'+-',e.round(4),'diff',(a-m).round(4))
