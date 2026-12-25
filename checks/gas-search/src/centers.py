"""where is the object in each exposure? predicted sky position + one common pointing offset per object, measured on all its exposures together -> results/centers.json"""
import sys,json,warnings,numpy as np; warnings.filterwarnings('ignore')
from astropy.io import fits; from astropy.wcs import WCS; from scipy.ndimage import gaussian_filter as GF,shift,median_filter
MAXR={'39P':15.,'2007UK126':12.,'2016BP81':12.}
def one(f):
    h=fits.open(f); H=h['SCI'].header; p=h[0].header; W=WCS(H).celestial; x,y=map(float,W.all_world2pix(H.get('MT_RA',p['TARG_RA']),H.get('MT_DEC',p['TARG_DEC']),0))
    w=h['WCS-TABLE'].data['wavelength'].ravel() if 'WCS-TABLE' in h else H['CRVAL3']+H['CDELT3']*(np.arange(H['NAXIS3'])+1-H['CRPIX3']); lo,hi=(1.,2.4) if w[0]<1 else (3.5,4.1); k=(w>lo)&(w<hi)
    s=h['SCI'].data[k].astype(float); s[(h['DQ'].data[k]&1)>0]=np.nan; s[s==0]=np.nan; im=np.nanmedian(s,0); im-=np.nanmedian(im); h.close(); q=np.nan_to_num(im); m=median_filter(q,3); q=np.where(q>4*np.maximum(m,1e-9)+5*np.median(abs(q)),m,q); return x,y,q
def roundness(q,s=1.4):
    # how strongly each point is a ROUND bright spot (a stripe curves in one direction only)
    a,b,c=GF(q,s,order=(2,0)),GF(q,s,order=(0,2)),GF(q,s,order=(1,1)); l=(a+b)/2+np.sqrt(((a-b)/2)**2+c**2); return np.where(l<0,-l,0)   # weakest downward curvature
def peak(q,x,y,R):
    yy,xx=np.indices(q.shape); z=np.where(np.hypot(xx-x,yy-y)<R,roundness(q),-9); j,i=np.unravel_index(z.argmax(),z.shape); cx,cy=float(i),float(j)
    for _ in range(5): g=np.exp(-((xx-cx)**2+(yy-cy)**2)/6)*np.clip(roundness(q,1.),0,None); cx,cy=(g*xx).sum()/g.sum(),(g*yy).sum()/g.sum()
    return cx,cy
if __name__=='__main__':
    G=json.load(open('results/geom.json')); o={}; C={}
    for g in G.values(): o.setdefault((g['t'],g['grat'],int(g['mjd'])),[]).append(g['path'])
    for k,fs in o.items():
        D=[one(f) for f in fs]; st=[]
        for x,y,q in D:
            z=np.zeros((61,61)); a,b=q.shape; z[:min(a,61),:min(b,61)]=q[:61,:61]; st.append(shift(z,(30-y,30-x),order=1))
        st=np.median(st,0) if len(st)>2 else np.min(st,0); cx,cy=peak(st,30,30,MAXR.get(k[0],8.)); ox,oy=cx-30,cy-30; bad=0; s=[]
        for f,(x,y,q) in zip(fs,D):
            a,b=peak(q,x+ox,y+oy,2.); d=np.hypot(a-x-ox,b-y-oy)
            if not d<.6: a,b=x+ox,y+oy; bad+=1
            yy,xx=np.indices(q.shape); r=np.hypot(xx-a,yy-b); u=q[(r>8)&(q!=0)]; s.append(q[r<2.5].mean()/(1.4826*np.median(abs(u-np.median(u)))+1e-9)); C[f]=(float(a),float(b))
        print(k,'offset px %.1f %.1f'%(ox,oy),'fixed',bad,'of',len(fs),'object/noise',np.round(s,1),flush=True)
    json.dump(C,open('results/centers.json','w'),indent=0)
