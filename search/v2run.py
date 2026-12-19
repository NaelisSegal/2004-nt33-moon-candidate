import v2all; from v2all import *
def inj(s,t,im,r,an,dm):
    x,y=r*np.cos(an),r*np.sin(an); out=[]
    for i,o in enumerate(s.fr):
        c=s.c+s.j[i]; Bs=basis(*[np.array(v) for v in phase(o,c+np.array([x,y]))],True); out.append(np.array([im[i][b]+s.A[i,b]*10**(-.4*dm)*kev(s.K[b],o.X-c[0]-x,o.Y-c[1]-y,o.pa,Bs) for b in range(NB)]))
    return any(np.hypot(p['x']-x,p['y']-y)<.12 and p['ok'] for p in find(s,out,nmax=2))
SEP=(.25,.3,.4,.5,.7,1.,1.4)
def full(t):
    ft=ST[t][1]; s=Final(L[t],KSS[t],ft,modes(t,NM)); s.setbias(t); im=[o.im for o in L[t]]; s.sign=1; P=find(s,im); s.sign=-1; N=find(s,im,-1); s.sign=1; C,V,st,sg=s.maps(s.amps(im)); lim={}
    for r in (SEP if not os.environ.get('NOINJ') else ()):
        l=[]
        for k in range(8):
            an=2*np.pi*(k+.5)/8
            if not inj(s,t,im,r,an,0.): l.append(-1.); continue
            lo,hi=0.,9.
            for _ in range(5): mid=(lo+hi)/2; lo,hi=(mid,hi) if inj(s,t,im,r,an,mid) else (lo,mid)
            l.append(lo)
        lim[r]=l
    return t,ft[3],P,N,depth(s,im),[scram(s,im,k) for k in (1,2,3)],lim,float(np.median(s.A[:,2])),(st/sg).astype('f4'),len(L[t]),L[t][0].date
if __name__=='__main__':
    nm=v2all.load(4,False); v2all.NM=30; v2all.finish(nm); globals().update({k:getattr(v2all,k) for k in ('L','S','K','good','ST','KSS','NM','RM','KS0')})
    if len(sys.argv)>1: nm=sys.argv[1].split(',')
    with ProcessPoolExecutor(6,mp_context=FK) as X: res=list(X.map(full,nm))
    pickle.dump(res,open('out/v2test.pkl' if len(sys.argv)>1 else 'out/v2final.pkl' if not os.environ.get('NOINJ') else 'out/v2find.pkl','wb')); print('done',len(res))
