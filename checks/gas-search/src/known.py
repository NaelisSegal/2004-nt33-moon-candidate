import sys,glob,numpy as np,json; sys.path.insert(0,'src'); from halo import *
from concurrent.futures import ProcessPoolExecutor
def job(a):
    try: return run(*a)
    except Exception as e: return dict(f=a[0],t='?',g=a[1],A=None,wrong=[],err=repr(e))
def summ(rs,g):
    """combine exposures of one object: Z per exposure = A/E over the scatter at wrong wavelengths; combined with same weights at every wavelength"""
    rs=[r for r in rs if r['A'] is not None]
    if not rs: return None
    ls=sorted(set.intersection(*[{round(x[0],4) for x in r['wrong']} for r in rs])); W=np.array([[dict((round(x[0],4),x[1:]) for x in r['wrong'])[l] for l in ls] for r in rs]) # exp,lam,(A,E)
    comb=lambda A,E:((A/E**2).sum(0)/(1/E**2).sum(0),1/np.sqrt((1/E**2).sum(0)))
    a,e=comb(np.array([r['A'] for r in rs]),np.array([r['E'] for r in rs])); wa,we=comb(W[...,0],W[...,1]); z=wa/we; near=abs(np.array(ls)-L0[g])<.6
    zz=z[near]; s=max(1.4826*np.median(abs(zz-np.median(zz))),zz.std()*.7,1.); return dict(A=a,E=e*s,sn=a/e/s,infl=s,off=np.median(zz)/s,each=[r['A']/r['E'] for r in rs],maxw=abs(zz).max()/s,n=len(rs))
if __name__=='__main__':
    G=json.load(open('results/geom.json')) if glob.glob('results/geom.json') else {}
    fs=sorted(glob.glob('data/*nrs1_s3d.fits')); 
    with ProcessPoolExecutor(2) as ex: R=list(ex.map(job,[(f,g) for f in fs for g in L0]))
    import collections; o=collections.OrderedDict()
    for r in R:
        if 'err' in r: print(r['f'],r['g'],r['err']); continue
        o.setdefault((r['t'],r['g']),[]).append(r)
    RD={'39P':(5.82,5.50),'LONEOS':(7.2,6.9),'29P':(6.0,5.6),'LEMMON':(5.8,5.3),'LD2ATLAS':(4.7,4.0),'PANSTARRS':(10.1,9.8),'C2014UN271':(17.,17.),'C2014UN271-COPY':(17.,17.)}
    for (t,g),rs in o.items():
        s=summ(rs,g); 
        if s: print(f"{t:16s}{g:4s} strength {s['sn']:6.1f} each {np.round(s['each'],1)} infl {s['infl']:.1f} off {s['off']:.1f} maxwrong {s['maxw']:.1f}  A {s['A']:.2e}+-{s['E']:.1e} Q {toQ(g,s['A'],*RD.get(t,(9,9))):.2e}+-{toQ(g,s['E'],*RD.get(t,(9,9))):.1e}")
