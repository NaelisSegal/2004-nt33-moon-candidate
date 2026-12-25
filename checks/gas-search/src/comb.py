"""combine exposures: take off the local level at wrong wavelengths, weight by real scatter"""
import numpy as np,pickle,json; from halo import *
HALF={'CO2':.05,'CH4':.11,'CO':.08}
def mask(q,g,grat,w=1.):   # wrong wavelengths for gas g: clear of all three gases
    k=np.ones(len(q),bool)
    for o in L0: k&=abs(q-L0[o])>HALF[o]+HALF[g]*.8
    return k
NEAR={'CO2':.45,'CH4':.45,'CO':.75}
_B={}
def bright(r,q,g):
    k=(id(r['spec']),g,len(q),float(q[0]))
    if k not in _B: _B[k]=(r['spec'],bright_(r,q,g))
    return _B[k][1]
def bright_(r,q,g):
    """object brightness at each wavelength, blurred to the width of the gas band"""
    w,s=r["w"],r["spec"]; return np.array([np.nansum(s*(b:=band(w,g,l,r["grat"])))/b.sum() if (b:=band(w,g,l,r["grat"])).sum()>0 else np.nan for l in q])
def clean(q,A,g,grat,br=None):
    """A minus the median of wrong places in a ring of wavelengths round each point"""
    k=mask(q,g,grat); o=np.full(len(q),np.nan)
    for i,l in enumerate(q):
        d=abs(q-l); j=k&(d>HALF[g]*.8)&(d<.35)&np.isfinite(A)
        if j.sum()>=6: o[i]=A[i]-(np.median(A[j]) if br is None else np.median(A[j])*min(1.,br[i]/np.median(br[j])))
    return o,k
import os; VER=os.environ.get('VER','3')   # 1: constant level, 3: level follows the object's brightness downwards
def combine(rs,g):
    q=rs[0]['o'][g][0]; Z=[];S=[]
    for r in rs:
        a,k=clean(q,r['o'][g][1][:,0],g,r['grat'],bright(r,q,g) if VER=='3' and 'spec' in r else None); n=k&(abs(q-L0[g])<NEAR[g])&np.isfinite(a)
        if n.sum()<8: continue
        s=max(1.4826*np.median(abs(a[n])),.8*np.sqrt(np.mean(a[n]**2))); Z.append(a); S.append(s)
    if not Z: return None
    Z,S=np.array(Z),np.array(S); w=1/np.maximum(S,np.median(S)*.5)**2; m=(np.where(np.isfinite(Z),Z,0)*w[:,None]).sum(0)/(np.isfinite(Z)*w[:,None]).sum(0)
    n=k&(abs(q-L0[g])<NEAR[g])&np.isfinite(m); s=max(1.4826*np.median(abs(m[n])),.8*np.sqrt(np.mean(m[n]**2))); i=np.argmin(abs(q-L0[g])); j=abs(q-L0[g])<HALF[g]; pk=q[j][np.nanargmax(np.nan_to_num(m[j],nan=-9))]-L0[g]
    return dict(Z=Z,S=S,A=m[i],E=s,sn=m[i]/s,each=Z[:,i]/S,peak=pk,maxw=np.nanmax(m[n])/s,minw=np.nanmin(m[n])/s,q=q,m=m,nexp=len(S))
