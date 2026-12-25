"""halo spectrum: light beside the object at each wavelength, after removing the object's own profile taken from both sides in wavelength"""
import numpy as np,warnings,json,os
from astropy.io import fits
from scipy.signal import fftconvolve
warnings.filterwarnings('ignore')
CEN=json.load(open('results/centers.json')) if os.path.exists('results/centers.json') else {}
K=1.4388; L0={'CO2':4.26,'CH4':3.31,'CO':4.67}; G1={'CO2':2.86e-3,'CH4':4.0e-4,'CO':2.46e-4}   # photons/s per molecule at 1 au
WIDE={'CO2':.16,'CH4':.30,'CO':.20}
import os; NM=int(os.environ.get('NM','0')); RCG={'CO2':0.,'CH4':.15,'CO':.15}   # number of ripple shapes removed; radius of ignored core, arcsec
def lines(g,T=40):
    L=[]
    if g=='CH4':
        P={1:3009.0,2:2999.0,3:2988.9,4:2978.8,5:2968.6,6:2958.2,7:2947.8}; Q={1:3018.8,2:3018.6,3:3018.3,4:3018.0,5:3017.5,6:3017.0}; R={0:3028.75,1:3038.5,2:3048.2,3:3057.7,4:3067.2,5:3076.6,6:3085.8}; G={0:5,1:9,2:25,3:77,4:117,5:165,6:273,7:345}; n=lambda J:G[J]*np.exp(-5.24*J*(J+1)*K/T)
        L=[(v,n(J)*(2*J-1)/3/(2*J+1)) for J,v in P.items()]+[(v,n(J)/3) for J,v in Q.items()]+[(v,n(J)*(2*J+3)/3/(2*J+1)) for J,v in R.items()]
    else:
        v0,B0,B1,js=(2143.27,1.9225,1.9050,range(0,25)) if g=='CO' else (2349.14,.39022,.38714,range(0,70,2))
        for J in js:
            n=np.exp(-B0*J*(J+1)*K/T); L.append((v0+B1*(J+1)*(J+2)-B0*J*(J+1),n*(J+1)))
            if J: L.append((v0+B1*J*(J-1)-B0*J*(J+1),n*J))
    return np.array([(1e4/v,s) for v,s in L])
def fwhm(l,grat): # instrument sharpness, um
    return l/np.interp(l,[2,3,4,5],[65,130,210,310]) if grat=='PRISM' else 2.2*.00179 if grat=='G395M' else 2.2*.000665
def band(w,g,lc,grat,T=40):
    q=lines(g,T); s=fwhm(L0[g],grat)/2.355; b=np.zeros(len(w)); d=lc-L0[g]
    for l,a in q: b+=a*np.exp(-(w-l-d)**2/2/s**2)
    return b/(q[:,1].sum()*s*np.sqrt(2*np.pi))            # integral over wavelength = 1
class Cube:
    def __init__(c,f,rmax=1.2):
        h=fits.open(f); p=h[0].header; H=h['SCI'].header; c.grat=p['GRATING']; c.t=p['TARGPROP'].strip(); c.f=f
        w=h['WCS-TABLE'].data['wavelength'].ravel().astype(float) if 'WCS-TABLE' in h else H['CRVAL3']+H['CDELT3']*(np.arange(H['NAXIS3'])+1-H['CRPIX3'])
        k=(w>2.85)&(w<5.2); s=h['SCI'].data[k].astype(float); s[(h['DQ'].data[k]&1)>0]=np.nan; s[s==0]=np.nan; c.w=w[k]; c.px=H['CDELT2']*3600; h.close()
        j=(c.w>3.5)&(c.w<4.1); im=np.nanmedian(s[j],0); im=im-np.nanmedian(im)
        from scipy.ndimage import maximum_filter; fp=np.ones((3,3)); fp[1,1]=0; nb=maximum_filter(np.nan_to_num(im),footprint=fp); im=np.where(im>2.5*np.maximum(nb,3*np.nanstd(im)*0+1e-9),nb,im)   # single hot pixels must not pose as the object
        q=np.nan_to_num(im); q[:6]=q[-6:]=0; q[:,:6]=q[:,-6:]=0
        x,y=CEN[f]; yy,xx=np.indices(im.shape)
        c.x,c.y,c.im=x,y,im; r=np.hypot(yy-y,xx-x)*c.px; m=(r<rmax)&(np.isfinite(s[j]).mean(0)>.6); c.m=m; c.r=r[m]; c.dx=(xx-x)[m]*c.px; c.dy=(yy-y)[m]*c.px; c.s=s[:,m]; c.shape=im.shape
        # halo shape: 1/distance blurred by this exposure's own profile
        P=np.clip(np.nan_to_num(im),0,None)*(r<.8); P/=P.sum(); n=41; Y,X=np.mgrid[-n:n+1,-n:n+1]; o=(np.arange(9)-4)/9; R=np.zeros(Y.shape)
        for a in o:
            for b in o: R+=1/np.maximum(np.hypot(Y+a,X+b)*c.px,1e-9)/81
        R[n,n]=3.5255/c.px; c.H=fftconvolve(P,R,mode='same')[m]
    def plant(c,g,A,lc=None): d=c.copy(); d.s=c.s+A*band(c.w,g,lc or L0[g],c.grat)[:,None]*c.H; return d
    def copy(c): import copy; return copy.copy(c)
def meas(c,g,lc=None,full=False):
    try: return meas_(c,g,lc,full)
    except np.linalg.LinAlgError: return None
def meas_(c,g,lc=None,full=False):
    """brightness A of a halo line of gas g placed at wavelength lc (MJy/sr um at 1 arcsec), its formal error"""
    lc=lc or L0[g]; w=c.w; b=band(w,g,lc,c.grat); near=abs(w-lc)<WIDE[g]; on=near&(b>.04*b.max()); side=near&~on
    if not (w[0]<=lc-WIDE[g]*.6 and w[-1]>=lc+WIDE[g]*.6) or on.sum()<2 or side.sum()<12: return None
    D=c.s; x=(w-lc)/WIDE[g]; ok=np.isfinite(D); S=np.where(ok,D,0.); far=c.r>.8; bg=np.nanmedian(np.where(ok,D,np.nan)[near][:,far],1); core=c.r<.25
    xs=x[side]; Ss,oks=S[side],ok[side].astype(float); A=np.nansum(np.where(ok,D,np.nan)[near][:,core]-bg[:,None],1); A=A[side[near]]; B=bg[side[near]].copy()
    if np.median(A)<=0: return None
    sc=np.median(A); W=oks.copy(); var=np.ones(D.shape[1])
    for it in range(5):
        a1=A/sc; X0=(W*(a1**2)[:,None]).sum(0); X1=(W*(a1**2*xs)[:,None]).sum(0); X2=(W*(a1**2*xs**2)[:,None]).sum(0); Yb=(Ss-B[:,None])*W; Y0=(Yb*a1[:,None]).sum(0); Y1=(Yb*(a1*xs)[:,None]).sum(0); dt=X0*X2-X1**2; dt=np.where(dt>1e-9,dt,np.nan)
        T0=np.nan_to_num((Y0*X2-Y1*X1)/dt); T1=np.nan_to_num((Y1*X0-Y0*X1)/dt); T=T0+xs[:,None]*T1
        v=1/var; M=W*v; a=(M*T*T).sum(1); bb=(M*T).sum(1); d=M.sum(1); e=(M*T*Ss).sum(1); f=(M*Ss).sum(1); q=a*d-bb**2; A=sc*(e*d-f*bb)/q; B=(a*f-bb*e)/q
        R=Ss-B[:,None]-(A/sc)[:,None]*T; Rn=np.where(oks>0,R,np.nan); sd=1.4826*np.nanmedian(abs(Rn),0); fl=np.nanmedian(sd[far]); sd=np.maximum(np.nan_to_num(sd,nan=1e9),.7*fl); W=oks*(abs(R)<5*sd); var=sd**2*max(1.,side.sum()/(side.sum()-2.))
    # wavelengths under test: brightness, background and halo together
    So,oo,xo=S[on],ok[on].astype(float),x[on]; To=T0+xo[:,None]*T1; h=np.zeros(on.sum()); eh=h.copy(); res=[]; good=(T0!=0)&(c.r>RCG[g])
    M_=np.zeros((0,len(var)))
    if NM: # ripple shapes: the main patterns left over at the side wavelengths, scaled by the object's brightness
        U=np.where(W>0,R,0)/np.sqrt(var); M_=np.linalg.svd(U,full_matrices=False)[2][:NM]*np.sqrt(var)
    for i in range(len(h)):
        F=np.c_[To[i],np.ones(len(var)),c.H,M_.T]; m=(oo[i]>0)&good
        for _ in range(3):
            FW=F[m]/var[m][:,None]; C=np.linalg.inv(F[m].T@FW); p=C@(FW.T@So[i][m]); rs=So[i]-F@p; m2=(oo[i]>0)&good&(abs(rs)<5*np.sqrt(var)); 
            if (m2==m).all(): break
            m=m2
        h[i]=p[2]; eh[i]=C[2,2]**.5; res.append(np.where(m,So[i]-np.delete(F,2,1)@np.delete(p,2),np.nan))
    bo=b[on]; wt=bo/eh**2; A_=(wt*h).sum()/(wt*bo).sum(); E_=1/np.sqrt((bo**2/eh**2).sum())
    if not full: return A_,E_
    res=np.array(res); mp=np.nansum(res*bo[:,None],0)/np.nansum(np.isfinite(res)*bo[:,None]**2,0); return A_,E_,dict(w=w[on],h=h,eh=eh,map=mp,obj=float(np.median(A)))
def toQ(g,A,r,d):
    """halo line brightness -> molecules/s"""
    ph=A*1e-20/(6.626e-34*L0[g]); ph=ph/1.0           # photons/s/m2/sr at 1 arcsec from the object (MJy/sr um -> divide by h lambda)
    N=ph*4*np.pi*r**2/G1[g]; v=580/np.sqrt(r); return 4*v*d*725270.*N
def wrong(g,grat):
    """wavelengths where no gas of ours glows, on a grid independent enough to judge noise"""
    lo,hi=(3.05,5.05); st=.02 if grat=='PRISM' else .006; q=np.arange(lo,hi,st); keep=np.ones(len(q),bool); width={'CO2':.05,'CH4':.11,'CO':.09}
    for o in L0: keep&=abs(q-L0[o])>width[o]+width[g]*.8
    return q[keep]
def run(f,g):
    c=Cube(f); z=meas(c,g); W=[(l,)+m for l in wrong(g,c.grat) if (m:=meas(c,g,l))]
    return dict(f=f,t=c.t,g=g,A=z and z[0],E=z and z[1],wrong=W)
