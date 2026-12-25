import glob,numpy as np,warnings,os; warnings.filterwarnings('ignore'); from astropy.io import fits; from astropy.wcs import WCS; from scipy.ndimage import gaussian_filter as G,maximum_filter,median_filter
from astropy.time import Time
EPH={'2009-06-24':('2009-06-24T14:00',312.66392,14.84003,-2.40898,.830301),'2009-08-06':('2009-08-06T11:00',311.80535,14.84630,-3.18855,-.78347),'2011-08-16':('2011-08-16T08:00',314.72254,16.11859,-3.09918,-1.03971)}
def load(day):
    R=[]
    for f in sorted(glob.glob('raw/N'+day.replace('-','')+'*.fits')):
        H=fits.open(f); p=H[0].header; b='J' if p['FILTER1'][0]=='J' else 'Y' if 'Y_' in p['FILTER2'] else 'H2O' if 'H2O' in p['FILTER2'] else 'CH4' if 'CH4' in p['FILTER2'] else p['FILTER1'][0]
        t=Time(p['DATE-OBS']+'T'+p['UT']); R.append(dict(f=f,day=p['DATE-OBS'],t=t.mjd+p['EXPTIME']/2/86400,band=b,exp=p['EXPTIME'],w=WCS(H[1].header),raw=H[1].data.astype('f4')))
    return R
def place(r):
    T,ra,de,mr,md=EPH[r['day']]; h=(r['t']-Time(T).mjd)*24; return ra+mr*h/3600/np.cos(np.radians(de)),de+md*h/3600
def reduce(R):
    """sky and flat from the other dithers in the same filter; cached"""
    import pickle
    day=R[0]['day']; c=f'cache_{day}.pkl'
    if os.path.exists(c): return pickle.load(open(c,'rb'))
    C=[r for r in R if r['band'] in ('J','H','K','H2O','CH4')]; bb=max({r['band'] for r in C},key=lambda b:np.median([np.median(r['raw']) for r in C if r['band']==b])); a=np.array([r['raw']/np.median(r['raw']) for r in C if r['band']==bb]); a=np.median(a,0); BAD=abs(a-median_filter(a,5))>.15
    for b in {r['band'] for r in R}:
        S=[r for r in R if r['band']==b]; D=np.array([r['raw'] for r in S]); m=np.array([np.median(d[60:-60:3,60:-60:3]) for d in D]); N=D/m[:,None,None]; a=np.median(N,0); bad0=(a<.5)|(a>1.6)|~np.isfinite(a)|BAD
        for i,r in enumerate(S):
            o=np.argsort([abs(x['t']-r['t']) for x in S])[1:10]; sk=np.median(N[o],0) if len(S)>3 else a; q=np.where(bad0,1,sk); d=D[i]/q-m[i]; d-=np.median(d[60:-60:3,60:-60:3]); d[bad0]=np.nan; z=np.isnan(d); e=np.where(z,0,d); d=np.where(z,G(e,1)/np.maximum(G((~z).astype('f4'),1),1e-3),d); bad=G(z.astype('f4'),1)>.6; d[bad]=0; r['im']=d; r['bad']=bad; r['nsky']=len(o); r.pop('raw')
    pickle.dump(R,open(c,'wb')); return R
if __name__=='__main__':
    import sys; reduce(load(sys.argv[1])); print('ok',sys.argv[1])
