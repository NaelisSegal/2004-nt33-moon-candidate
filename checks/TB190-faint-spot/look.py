import sys,os,json,warnings,numpy as np; warnings.filterwarnings('ignore'); from astropy.io import fits; from scipy.ndimage import map_coordinates,gaussian_filter
from concurrent.futures import ThreadPoolExecutor
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); PX=.1; g=np.arange(-.8,.801,.05); GX,GY=np.meshgrid(g,g); RR=np.hypot(GX,GY); BANDS={'0.85-1.6':(.85,1.6),'1.6-2.45':(1.6,2.45),'0.85-2.45':(.85,2.45)}
def one(m):
    try:
        h=fits.open('data/'+m[2]); H=h[1].header; P={**dict(h[0].header),**dict(H)}; s=h['SCI'].data.astype(float); s[(h['DQ'].data&1)>0]=np.nan; s[s==0]=np.nan; w=H['CRVAL3']+H['CDELT3']*(np.arange(len(s))+1-H['CRPIX3']); t=np.radians(P['PA_APER']); px=H['CDELT2']*3600; o={}
        for b,(lo,hi) in BANDS.items():
            im=np.nanmedian(s[(w>lo)&(w<hi)],0); im=im-np.nanmedian(im)
            if b=='0.85-1.6':
                q=np.nan_to_num(im); q[:4]=q[-4:]=0; q[:,:4]=q[:,-4:]=0; y,x=np.unravel_index(gaussian_filter(q,1).argmax(),q.shape)
                for _ in range(8): yy,xx=np.indices(im.shape); k=np.exp(-((xx-x)**2+(yy-y)**2)*px**2/2/.07**2)*np.clip(np.nan_to_num(im),0,None); x,y=(k*xx).sum()/k.sum(),(k*yy).sum()/k.sum()
            X=GX*np.cos(t)-GY*np.sin(t); Y=GX*np.sin(t)+GY*np.cos(t); c=[y+Y/px,x+X/px]; ok=np.isfinite(im); z=map_coordinates(np.where(ok,im,0),c,order=3); z[map_coordinates(ok*1.,c,order=1)<.9]=np.nan; o[b]=z/np.nansum(z[RR<.2])
        return m[0],int(P['PATT_NUM']),P['PA_APER'],o
    except Exception as e: return m[0],0,repr(e)[:60],None
M=[m for m in json.load(open('repo/search/manifest.json')) if str(m[1])=='2418']
with ThreadPoolExecutor(4) as ex: R=[r for r in ex.map(one,M)]
D={}
for n,k,pa,o in R:
    if o is None: print('bad',n,pa); continue
    D.setdefault(n,{})[k]=(pa,o)
D={n:v for n,v in D.items() if set(v)>={1,2,3,4}}; N=list(D); print(len(N),'objects with 4 steps, px',PX)
KN='2002UX25 1999TC36 Lempo MorsSomnus MORS-SOMNUS QY297 2001QY297 2007UK126 2015SO20 2003AZ84'.split(); T=['2004NT33','2005TB190']; REF=[n for n in N if n not in KN+T]
fitr=(RR<.22)
def left(n,k,b):
    im=D[n][k][1][b]; tm=np.nanmedian([D[r][k][1][b] for r in REF if r!=n],0); gy,gx=np.gradient(tm); A=np.array([tm,gx,gy]); u=fitr&np.isfinite(im)&np.isfinite(tm); q=np.linalg.lstsq(A[:,u].T,im[u],rcond=None)[0]; r=(im-np.tensordot(q,A,1)); return r-np.nanmedian(r[(RR>.55)&(RR<.8)])
beam=RR<.09; unit=np.nanmedian([[np.nanmean(D[r][k][1]['0.85-2.45'][beam]) for r in REF] for k in (1,2,3,4)])
def spot(r): return np.array([[np.nanmean(r[np.hypot(GX-x,GY-y)<.09]) if .2<np.hypot(x,y)<.5 else np.nan for x in g] for y in g])/unit
Z={(n,k,b):spot(left(n,k,b)) for n in REF+T for k in (1,2,3,4) for b in BANDS}
def sky(x,y,pa): t=np.radians(pa); X=x*np.cos(t)-y*np.sin(t); Y=x*np.sin(t)+y*np.cos(t); return np.degrees(np.arctan2(-X,Y))%360
def best(m): i=np.nanargmax(m); y,x=divmod(i,len(g)); return g[x],g[y],m.flat[i]
b='0.85-2.45'; S={n:np.nanmean([Z[n,k,b] for k in (1,2,3,4)],0) for n in REF+T}; med=np.nanmedian([S[n] for n in REF],0); sd=1.4826*np.nanmedian([abs(S[n]-med) for n in REF],0); ring=lambda x,y:abs(RR-np.hypot(x,y))<.04
for n in T:
    pa=D[n][1][0]; print('\n==',n,'roll %.1f'%pa); x,y,v=best(S[n]/sd); i,j=np.argmin(abs(g-y)),np.argmin(abs(g-x)); print('most unusual place, 4 exposures averaged: %.2f" direction %.0f brightness %.2f%% = %.1f x normal scatter there'%(np.hypot(x,y),sky(x,y,pa),100*S[n][i,j],v))
    others=sorted([np.nanmax(S[r]/sd) for r in REF])[::-1]; print('strongest place beside each ordinary object (x scatter):',np.round(others[:10],1),'median %.1f'%np.median(others),'| ones stronger than this:',sum(o>=v for o in others),'of',len(others))
    print('same detector place, ordinary objects brighter there:',sum(S[r][i,j]>=S[n][i,j] for r in REF),'of',len(REF))
    for b2 in BANDS: print(b2,'brightness at that place by exposure %:',np.round([100*Z[n,k,b2][i,j] for k in (1,2,3,4)],2),'scatter of others %:',np.round([148.26*np.nanmedian([abs(Z[r,k,b2][i,j]) for r in REF]) for k in (1,2,3,4)],2))
    for k in (1,2,3,4):
        sk=1.4826*np.nanmedian([abs(Z[r,k,b]) for r in REF],0); xx,yy,vv=best(Z[n,k,b]/sk); print(' exposure',k,'alone: most unusual %.2f" direction %.0f, %.1f x scatter, brightness %.2f%%'%(np.hypot(xx,yy),sky(xx,yy,pa),vv,100*Z[n,k,b][np.argmin(abs(g-yy)),np.argmin(abs(g-xx))]))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
f,a=plt.subplots(2,5,figsize=(15,6.2))
for r,n in enumerate(T):
    pa=D[n][1][0]; t=np.radians(pa); xi=GX*np.cos(t)+GY*np.sin(t); yi=-GX*np.sin(t)+GY*np.cos(t)
    for c in range(5):
        m=100*(S[n] if c==4 else Z[n,c+1,b]); ok=np.isfinite(m); q=map_coordinates(np.where(ok,m,0),[(yi+.8)/.05,(xi+.8)/.05],order=1); q[map_coordinates(ok*1.,[(yi+.8)/.05,(xi+.8)/.05],order=1)<.9]=np.nan; h=a[r,c].imshow(q,origin='lower',extent=[-.8,.8,-.8,.8],vmin=-4 if r==0 else -2.5,vmax=4 if r==0 else 2.5,cmap='RdBu_r'); a[r,c].set_title(f'{n} '+('average' if c==4 else f'exposure {c+1}'),fontsize=9); a[r,c].plot(0,0,'k+'); a[r,c].set_xlabel('west ->   (arcsec, north up)',fontsize=7); plt.colorbar(h,ax=a[r,c],shrink=.7)
plt.tight_layout(); plt.savefig('tb190/look.png',dpi=70)
