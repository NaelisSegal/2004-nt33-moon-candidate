import sys,os,json,warnings,numpy as np; warnings.filterwarnings('ignore'); from astropy.io import fits; from scipy.ndimage import map_coordinates,gaussian_filter
from concurrent.futures import ThreadPoolExecutor
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); PX=.1; g=np.arange(-.8,.801,.05); GX,GY=np.meshgrid(g,g); RR=np.hypot(GX,GY); BANDS={'0.85-1.6':(.85,1.6),'1.6-2.45':(1.6,2.45),'0.85-2.45':(.85,2.45),'0.7-1.1':(.7,1.1),'1.1-1.45':(1.1,1.45),'2.0-2.45':(2.0,2.45),'3.3-4.2':(3.3,4.2)}
def one(m):
    try:
        h=fits.open('data/'+m[2]); H=h[1].header; P={**dict(h[0].header),**dict(H)}; s=h['SCI'].data.astype(float); s[(h['DQ'].data&1)>0]=np.nan; s[s==0]=np.nan; w=H['CRVAL3']+H['CDELT3']*(np.arange(len(s))+1-H['CRPIX3']); t=np.radians(P['PA_APER']); px=H['CDELT2']*3600; o={}
        for b,(lo,hi) in BANDS.items():
            im=np.nanmedian(s[(w>lo)&(w<hi)],0); im=im-np.nanmedian(im)
            if b=='0.85-1.6':
                q=np.nan_to_num(im); q[:4]=q[-4:]=0; q[:,:4]=q[:,-4:]=0; y,x=np.unravel_index(gaussian_filter(q,1).argmax(),q.shape)
                for _ in range(8): yy,xx=np.indices(im.shape); k=np.exp(-((xx-x)**2+(yy-y)**2)*px**2/2/.07**2)*np.clip(np.nan_to_num(im),0,None); x,y=(k*xx).sum()/k.sum(),(k*yy).sum()/k.sum()
            X=GX*np.cos(t)-GY*np.sin(t); Y=GX*np.sin(t)+GY*np.cos(t); c=[y+Y/px,x+X/px]; ok=np.isfinite(im); z=map_coordinates(np.where(ok,im,0),c,order=3); z[map_coordinates(ok*1.,c,order=1)<.9]=np.nan; o[b]=z/np.nansum(z[RR<.2])
        o['info']=(float(np.nansum(np.where(RR<.2,z,0))),P['MJD-AVG'] if 'MJD-AVG' in P else m[4],P['MT_RA'],P['MT_DEC']); return m[0],int(P['PATT_NUM']),P['PA_APER'],o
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

b='0.85-2.45'; n='2005TB190'; K=(1,2,3,4); S={r:np.nanmean([Z[r,k,b] for k in K],0) for r in REF+T}; med=np.nanmedian([S[r] for r in REF],0); sd=1.4826*np.nanmedian([abs(S[r]-med) for r in REF],0); v=S[n]/sd; i,j=divmod(np.nanargmax(v),len(g)); pa=D[n][1][0]
print('A. objects with a strongest place > 6x scatter, or bright at TB190 place'); 
for r in REF:
    x,y,q=best(S[r]/sd)
    if q>6 or S[r][i,j]>.6*S[n][i,j]: print('  ',r,'roll %.0f'%D[r][1][0],'%.1fx at %.2f" sky %.0f det (%.2f,%.2f)'%(q,np.hypot(x,y),sky(x,y,D[r][1][0]),x,y),'at TB190 place %.2f%%, by exposure'%(100*S[r][i,j]),np.round([100*Z[r,k,b][i,j] for k in K],2))
print('   TB190 det place (%.2f,%.2f)'%(g[j],g[i]))
print('B. sky motion of TB190 (arcsec E,N) from step 1:',[(round((D[n][k][1]['info'][2]-D[n][1][1]['info'][2])*3600,3),round((D[n][k][1]['info'][3]-D[n][1][1]['info'][3])*3600,3)) for k in K])
print('C. place and brightness by colour, 4 exposures averaged')
for c in BANDS:
    Q={r:np.nanmean([Z[r,k,c] for k in K],0) for r in REF+[n]}; m=np.nanmedian([Q[r] for r in REF],0); d=1.4826*np.nanmedian([abs(Q[r]-m) for r in REF],0); x,y,q=best(Q[n]/d); print('  ',c,'best %.2f" sky %.0f %.1fx'%(np.hypot(x,y),sky(x,y,pa),q),'| at the main place %.2f%% = %.1fx'%(100*Q[n][i,j],Q[n][i,j]/d[i,j]))
print('D. each exposure: brightest place in % (not scatter-weighted)')
for k in K: x,y,q=best(np.where(abs(np.hypot(GX,GY)-.34)<.09,Z[n,k,b],np.nan)); print('  ',k,'%.2f" sky %.0f %.2f%%'%(np.hypot(x,y),sky(x,y,pa),100*q))
print('E. use only the 12 most similar objects as reference, by core shape')
def left2(n,k,c,pool,m):
    im=D[n][k][1][c]; u=(RR<.8)&(np.hypot(GX-g[j],GY-g[i])>.15)&np.isfinite(im); e=[]
    for r in pool:
        if r==n: continue
        q=D[r][k][1][c]; w=u&np.isfinite(q); a=(q[w]*im[w]).sum()/(q[w]**2).sum(); e.append((((im-a*q)[w]**2).sum(),r))
    ch=[r for _,r in sorted(e)[:m]]; tm=np.nanmean([D[r][k][1][c] for r in ch],0); gy,gx=np.gradient(tm); A=np.array([tm,gx,gy]); f=u&np.isfinite(tm)&(RR<.6); q=np.linalg.lstsq(A[:,f].T,im[f],rcond=None)[0]; r_=im-np.tensordot(q,A,1); return r_-np.nanmedian(r_[(RR>.55)&(RR<.8)])
for m in (6,12,25):
    f=lambda r:np.array([np.nanmean(left2(r,k,b,REF,m)[np.hypot(GX-g[j],GY-g[i])<.09])/unit for k in K]); a=f(n); o=np.array([f(r).mean() for r in REF]); print('   nearest',m,'TB190 by exposure %',np.round(100*a,2),'mean %.2f; others median %.2f scatter %.2f, brighter %d of %d'%(100*a.mean(),100*np.median(o),148.26*np.median(abs(o-np.median(o))),(o>=a.mean()).sum(),len(o)))
