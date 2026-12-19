import os; os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
import numpy as np,json,glob,pickle,sys,collections,warnings
from astropy.io import fits; from scipy.ndimage import gaussian_filter,map_coordinates,median_filter,binary_erosion
from scipy.optimize import least_squares; from scipy.spatial import cKDTree
from concurrent.futures import ProcessPoolExecutor
warnings.filterwarnings('ignore')
B=[(.75,.95),(.95,1.15),(1.15,1.38),(1.38,1.65),(1.65,1.95),(1.95,2.35)]; NB=len(B); PX=.1
DEV={'VP113':'jw04665001','QV89':'jw04665002','OS394':'jw04665003','RA109':'jw04665004','Alicanto':'jw04665005','SL102':'jw04665006','Sedna':'jw01272008','Lempo':'jw02418006','MorsSomnus':'jw02418045','QY297':'jw02418049','Gonggong':'jw01191015'}
def whole(f):
    import time; return os.path.exists(f) and os.path.getsize(f)%2880==0 and time.time()-os.path.getmtime(f)>40
def objects():
    O={k:sorted(glob.glob(f'data/{v}001_*_nrs1_s3d.fits')) for k,v in DEV.items()}; used={os.path.basename(f) for v in O.values() for f in v}
    g=collections.defaultdict(list)
    for t,p,f,e,m in json.load(open('manifest.json')):
        if f not in used and t not in('SEDNA',): g[t].append('data/'+f)
    for k,v in g.items():
        if not all(whole(f) for f in v): continue
        vis=sorted({os.path.basename(f)[:13] for f in v})
        for n,q in enumerate(vis): O[k+('' if len(vis)==1 else '_v%d'%(n+1))]=sorted(f for f in v if os.path.basename(f).startswith(q))
    return O
def prep1(f):
    c='cache/'+os.path.basename(f).replace('.fits','.npz')
    if os.path.exists(c): return c
    h=fits.open(f); s=h['SCI'].data.astype(float); d=h['DQ'].data; s[(d&1)>0]=np.nan; s[s==0]=np.nan; H=h['SCI'].header; p={**dict(H),**dict(h[0].header)}; w=H['CRVAL3']+H['CDELT3']*(np.arange(s.shape[0])+1-H['CRPIX3']); im=[];se=[]
    for lo,hi in B:
        k=(w>lo)&(w<hi); S=s[k].copy(); S-=np.nanmedian(S,axis=(1,2))[:,None,None]
        for _ in range(4):
            m=np.nanmedian(S,0); r=S-m; sd=1.4826*np.nanmedian(abs(r),0); S[abs(r)>4.5*np.maximum(sd,np.nanmedian(sd))]=np.nan
        n=np.isfinite(S).sum(0); a=np.nanmean(S,0); a[n<.3*k.sum()]=np.nan; im.append(a); se.append(np.nanstd(S,0)/np.sqrt(np.maximum(n,1)))
    # sky offset (image x to the right = west, y north) of array pixel 0 from the predicted object position, arcsec
    ra,de=p['MT_RA'],p['MT_DEC']; cd=np.cos(np.radians(de)); ox=-(H['CRVAL1']-ra)*cd*3600-(H['CRPIX1']-1)*PX; oy=(H['CRVAL2']-de)*3600-(H['CRPIX2']-1)*PX
    r1,d1,r0,d0=map(np.radians,(p['RA_V1'],p['DEC_V1'],ra,de)); den=np.sin(d1)*np.sin(d0)+np.cos(d1)*np.cos(d0)*np.cos(r0-r1); xi=np.cos(d0)*np.sin(r0-r1)/den; et=(np.cos(d1)*np.sin(d0)-np.sin(d1)*np.cos(d0)*np.cos(r0-r1))/den
    np.savez(c,im=np.array(im),se=np.array(se),ox=ox,oy=oy,pa=p['PA_APER'],v1=np.array([-xi,et])*206264.806*p.get('VA_SCALE',1.),date=p['DATE-OBS'],exp=p['EFFEXPTM'],mjd=p['EXPSTART']); return c
class F: pass
def frame(f):
    z=np.load(prep1(f)); o=F(); o.im,o.se=z['im'],z['se']; o.ox,o.oy,o.pa=float(z['ox']),float(z['oy']),float(z['pa']); o.v1=z['v1']; o.date=str(z['date']); ny,nx=o.im.shape[1:]; yy,xx=np.mgrid[:ny,:nx]; o.X,o.Y=xx*PX+o.ox,yy*PX+o.oy; return o
def rot(dx,dy,pa): t=np.radians(-pa); return dx*np.cos(t)-dy*np.sin(t),dx*np.sin(t)+dy*np.cos(t)
def phase(o,c):  # instrument-frame position of the object, in pixels (constant zero point unknown)
    u,v=rot(o.v1[0]+c[0],o.v1[1]+c[1],o.pa); return u/PX,v/PX
GS=.05; gg=np.arange(-2.6,2.6+1e-9,GS); GX,GY=np.meshgrid(gg,gg); RR=np.hypot(GX,GY)
def samp(o,img,c):  # image on the object-centred sky grid
    ok=np.isfinite(img); P=[(GY+c[1]-o.oy)/PX,(GX+c[0]-o.ox)/PX]; z=map_coordinates(np.where(ok,img,0),P,order=1,cval=0); g=map_coordinates(ok*1.,P,order=1,cval=0); z[g<.95]=np.nan; return z
def lock(fr):
    """one object position for all frames: brightest compact thing that stays put relative to the predicted position"""
    S=[]
    for o in fr:
        a=np.nanmean(o.im[1:5],0); g=np.isfinite(a); z=np.where(g,a,np.nanmedian(a)); h=gaussian_filter(z,.6)-median_filter(z,7); h[~binary_erosion(g,iterations=2)]=np.nan; S.append(samp(o,h,(0,0)))
    S=np.array(S); n=np.isfinite(S).sum(0); m=np.where(n>=max(2,len(fr)-1),np.sort(np.where(np.isfinite(S),S,np.inf),0)[0 if len(fr)<4 else 1],-np.inf); m[~np.isfinite(m)]=-9; y,x=np.unravel_index(m.argmax(),m.shape); c=np.array([gg[x],gg[y]])
    def res(p):
        r=[]
        for o in fr:
            a=np.nanmean(o.im[1:5],0); q=(np.hypot(o.X-c[0],o.Y-c[1])<.22)&np.isfinite(a); A=np.c_[np.exp(-((o.X[q]-p[0])**2+(o.Y[q]-p[1])**2)/2/.075**2),np.ones(q.sum())]; s=np.linalg.lstsq(A,a[q],rcond=None)[0]; e=(A@s-a[q])/abs(s[0]+1e-9); r.append(np.pad(e,(0,40-len(e))))
        return np.concatenate(r)
    return least_squares(res,c,diff_step=1e-3,x_scale=.05,bounds=(c-.15,c+.15)).x
if __name__=='__main__':
    os.makedirs('cache',exist_ok=True); O=objects()
    for t in DEV:
        fr=[frame(f) for f in O[t]]; c=lock(fr); 
        print(t,'object offset from prediction %.3f %.3f'%tuple(c),'instrument phase',[tuple(np.round(np.mod(phase(o,c),1),2)) for o in fr])
