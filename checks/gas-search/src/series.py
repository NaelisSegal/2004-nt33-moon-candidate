"""A(wavelength) for every exposure and gas -> results/series_<tag>.pkl ; usage: series.py tag set   (set: known | all)"""
import sys,json,pickle,os; sys.path.insert(0,'src'); from halo import *
from concurrent.futures import ProcessPoolExecutor
KNOWN={'39P','LONEOS','LEMMON','PANSTARRS','LD2ATLAS','C2014UN271-COPY','29P','2002XV93','CHIRON','MAKEMAKE'}
def grid(g,grat): 
    if grat=='PRISM': k=np.arange(-80,81); k=k[(k%2==0)|(abs(k)<=4)]; q=L0[g]+.01*k; return q[(q>3.03)&(q<5.0)]
    # gratings: about 45 places, uneven steps so the line pattern never lines up with itself, plus fine steps at the gas
    st={'G395M':.00179,'G395H':.000665}[grat]; rng=np.random.default_rng(1); o=np.sort(np.r_[-np.linspace(.03,.55,28),np.linspace(.03,.55,28)]+rng.uniform(-.004,.004,56)); q=L0[g]+np.sort(np.r_[o,np.arange(-4,5)*st]); return q[(q>3.03)&(q<5.05)]
def J(a):
    f,t=a
    try:
        c=Cube(f); o={}
        for g in L0:
            q=grid(g,c.grat); o[g]=(q,np.array([m if (m:=meas(c,g,l)) else (np.nan,np.nan) for l in q]))
        ob=np.nansum((c.s-np.nanmedian(c.s[:,c.r>.8],1)[:,None])[:,c.r<.3],1)
        return dict(f=f,t=c.t,grat=c.grat,o=o,w=c.w,spec=ob)
    except Exception as e: return dict(f=f,t=t,err=repr(e))
if __name__=='__main__':
    tag,st=sys.argv[1:3]; G=json.load(open('results/geom.json')); L=[(g['path'],g['t']) for g in G.values() if (g['t'].upper() in KNOWN) == (st=='known') and (len(sys.argv)<4 or g['grat'] in sys.argv[3].split(',')) ]
    with ProcessPoolExecutor(2) as ex: R=list(ex.map(J,L,chunksize=2))
    for r in R:
        if 'err' in r: print(r['f'],r['err'])
    pickle.dump(R,open(f'results/series_{tag}.pkl','wb')); print(tag,len(R))
