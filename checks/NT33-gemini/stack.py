from src import *; import sys,pickle; from scipy.ndimage import shift as SH
POS={'2009-06-24':(526.6,451.0),'2009-08-06':(519.1,491.4)}
def mk(day):
    R=sorted(pickle.load(open(f'cache_{day}.pkl','rb')),key=lambda r:r['t']); align(R); T0=np.mean([r['t'] for r in R]); _,_,de,mr,md=EPH[day]; v=np.array([-mr*24/PS,md*24/PS]); ref=R[len(R)//2]; q=ref['p']; q=q[np.argsort(-q[:,2])][:40]
    # refine shifts with bright matched stars, clipped mean
    for r in R:
        p=r['p']; D=[]
        for a in q:
            d=np.hypot(p[:,0]-r['sh'][0]-a[0],p[:,1]-r['sh'][1]-a[1]); j=d.argmin()
            if d[j]<1.5 and a[2]>8000 and a[3]<25000: D.append(p[j,:2]-a[:2])
        D=np.array(D); 
        if len(D)>2: m=np.median(D,0); D=D[np.hypot(*(D-m).T)<.5]; r['sh']=D.mean(0); r['she']=D.std(0)/np.sqrt(len(D))
        else: r['she']=np.array([9,9])
        r['v']=v*(r['t']-T0); r['noise']=1.48*np.median(abs(r['im'][60:-60:2,60:-60:2]))
    return R,q
def cut(r,x,y,h=20,move=False):
    """patch centred on reference place x,y, from picture r"""
    x=x+r['sh'][0]+(r['v'][0] if move else 0); y=y+r['sh'][1]+(r['v'][1] if move else 0); X,Y=int(round(x)),int(round(y)); m=h+4
    if X<m or Y<m or X>1023-m or Y>1023-m: return None
    if r['bad'][Y-7:Y+8,X-7:X+8].any(): return None
    c=SH(r['im'][Y-m:Y+m+1,X-m:X+m+1].astype(float),(Y-y,X-x),order=3)[4:-4,4:-4]; return c
if __name__=='__main__':
    day=sys.argv[1]; R,q=mk(day); O={}
    print(day,'star registration error px: median',np.round(np.median([r['she'] for r in R],0),3),'worst',np.round(np.max([r['she'] for r in R],0),2))
    for b in sorted({r['band'] for r in R}):
        S=[r for r in R if r['band']==b and r['she'].max()<.3]; L=[('NT33',*POS[day],True)]+[(f's{i}',a[0],a[1],False) for i,a in enumerate(q)]
        for n,x,y,mv in L:
            C=[(cut(r,x,y,move=mv),r['noise'],r['t']) for r in S]; C=[c for c in C if c[0] is not None]
            if len(C)<max(2,.6*len(S)): continue
            O[(b,n)]=dict(cube=np.array([c[0] for c in C]),noise=np.array([c[1] for c in C]),t=np.array([c[2] for c in C]),x=x,y=y)
        c=O.get((b,'NT33')); 
        if c: m=c['cube'].mean(0); yy,xx=np.indices(m.shape); q0=np.hypot(xx-20,yy-20); bg=np.median(m[(q0>12)&(q0<19)]); f=(m-bg)[q0<5].sum(); e=1.48*np.median(abs(m-bg)[q0>10])*np.sqrt((q0<5).sum()); print(b,'pictures',len(c['cube']),'NT33 flux %.0f S/N %.0f'%(f,f/e),'stars',sum(1 for k in O if k[0]==b)-1)
    pickle.dump(O,open(f'stack_{day}.pkl','wb'))
