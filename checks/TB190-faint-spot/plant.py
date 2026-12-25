"""Would the unchanged strong test (repo fits.py) pass a planted moon as faint as TB190's spot?"""
import sys,os,json,warnings,numpy as np; warnings.filterwarnings('ignore'); B=os.path.abspath(os.environ.get('MOONS_DIR','.'))  # folder holding a copy of this repo as 'repo', and the Webb data; R=B+'/repo/checks/NT33-known-moons'; os.chdir(R); sys.path[:0]=[R,B+'/repo/checks/NT33-review']
import fits as T; from fitting import band,read,peak; from scipy.ndimage import shift; from concurrent.futures import ProcessPoolExecutor
def job(a):
    n,f,pa,m=a
    try:
        w,z,h,p=read(B+'/data/'+f); im=band(w,z,.85,2.45)
        if m: q=np.nan_to_num(im-np.nanmedian(im)); r=3.2; im=im+m*shift(q,(r*np.cos(np.radians(pa)),-r*np.sin(np.radians(pa))),order=3)
        return n,pa,m,T.pair(im,(1.95,3.35),[2.6])[:3]
    except Exception as e: return n,pa,m,None
if __name__=='__main__':
    M=json.load(open(B+'/repo/search/manifest.json')); N='2013LU28 2004XA192 2005RN43 2004TY364 2002TC302 2003UZ413 2002XV93'.split(); F={}; [F.setdefault(m[0],[]).append(m[2]) for m in M]; N=[n for n in N if len(F.get(n,[]))==4]; rng=np.random.default_rng(1); J=[]
    for n in N:
        for m in (.01,.02,.05):
            pa=float(rng.uniform(0,360)); J+=[(n,f,pa,m) for f in sorted(F[n])]
    with ProcessPoolExecutor(5) as ex: res=list(ex.map(job,J))
    for m in (.01,.02,.05):
        ok=tot=0
        for n in N:
            q=[r for r in res if r[0]==n and r[2]==m and r[3]]
            if len(q)<4: continue
            pa=q[0][1]; d=np.array([r[3][1] for r in q]); s=np.array([r[3][0] for r in q]); mu=np.degrees(np.angle(np.exp(1j*np.radians(d)).mean())); dev=max(abs((d-mu+180)%360-180)); near=abs((d-pa+180)%360-180)<20; tot+=1; p=dev<=10 and s.min()>=.225; ok+=p; print(f'{m:.0%} {n} planted {pa:.0f} found {np.round(d).astype(int).tolist()} dist {np.round(s,2).tolist()} right way in {near.sum()} of 4 {"PASS" if p else ""}')
        print(f'== {m:.0%}: strong test passes {ok} of {tot}')
