import requests,re,numpy as np,json,importlib.util
from concurrent.futures import ThreadPoolExecutor
sp=importlib.util.spec_from_file_location('o','rep_orbit.py'); o=importlib.util.module_from_spec(sp); sp.loader.exec_module(o)
def hor(*a,**k):
    import time
    for q in range(5):
        v=hor1(*a,**k)
        if not isinstance(v,str): return v
        time.sleep(2)
    return v
def hor1(des,jds,c='500@-170'):
    r=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params={'format':'text','COMMAND':f"'{des}'",'OBJ_DATA':'NO','MAKE_EPHEM':'YES','EPHEM_TYPE':'OBSERVER','CENTER':f"'{c}'",'TLIST':"'"+"' '".join(f'{j:.6f}' for j in jds)+"'",'QUANTITIES':"'1,9,20'",'ANG_FORMAT':'DEG','CSV_FORMAT':'YES','SKIP_DAYLT':'NO','EXTRA_PREC':'YES'},timeout=40).text
    if '$$SOE' not in r: return r[-400:]
    return [[float(x) if re.match(r'^-?[\d.]+$',x.strip()) else None for x in l.split(',')] for l in r.split('$$SOE')[1].split('$$EOE')[0].strip().splitlines()]
E={'2001XR254':dict(P=125.579,a=9311.,e=.5561,i=41.08,Om=341.19,w=246.29,eps=151.97,epoch=2454300.0),
   'ORCUS':dict(P=9.539154,a=8999.8,e=.00091,i=105.03,Om=53.49,w=328.,eps=188.52,epoch=2454000.0)}
sig={'2001XR254':.048,'ORCUS':.00002}
from astropy.time import Time
chk={'2001XR254':[('2007-09-17',11.1853,-.3043,.1517),('2007-12-05',9.9554,-.1032,-.0138),('2009-12-12',10.01,-.0447,.1044)],'ORCUS':[('2006-10-31',20.8712,.2260,-.11307),('2006-11-16',14.1272,-.03718,.24113),('2015-04-05',9.12,-.0785,.2297)]}
A=json.load(open('t23a.json')); num={'ORCUS':'90482;','VARUNA':'20000;','2001XR254':'524366;','2003HG57':'612549;','2016BP81':'506121;','1992QB1':'15760;'}
ep={}
for r in A:
    if '-o' not in r['obs_id'][:10]: ep.setdefault(r['target_name'],[]).append((r['t_min']+r['t_exptime']/172800+2400000.5))
def row(k):
    j=sorted(ep[k]); return k,hor(num.get(k,f"DES={re.sub(r'^([0-9]{4})',lambda m:m[1]+' ',k)};"),[j[0],j[-1]] if len(j)<=4 else [j[0],j[3]])
for k,L in chk.items():
    J=[Time(d).jd+h/24 for d,h,_,_ in L]; H=hor(num[k],J,'500@399')
    for (d,h,x,y),j,v in zip(L,J,H): n=[z for z in v if z is not None]; p=o.predict(E[k],j,n[-5+0] if 0 else v[3],v[4],v[7]); print('check',k,d,'pred %.3f %.3f'%p,'Hubble',x,y)
with ThreadPoolExecutor(2) as ex: R=dict(ex.map(row,sorted(ep)))
for k,H in R.items():
    if isinstance(H,str): print(k,'HORIZONS?',H[-200:].replace('\n',' ')); continue
    a,b=H[0],H[-1]; D=a[7]; mv=3600*np.hypot((b[3]-a[3])*np.cos(np.radians(a[4])),b[4]-a[4]); km=D*725.27
    s=f"{k:10s} dist {D:.1f} au  0.25\"={.25*km:.0f} km  moves {mv:.2f}\" across its exposures"
    if k in E:
        j=sorted(ep[k])[0]; dph=360*(j-E[k]['epoch'])/E[k]['P']**2*sig[k]; P=[o.predict({**E[k],'eps':E[k]['eps']+q*dph},j,a[3],a[4],D) for q in(-1,0,1)]; s+='  MOON '+' / '.join(f'{np.hypot(*p):.3f}" PA {np.degrees(np.arctan2(*p))%360:.0f}' for p in P)+f' (phase +-{dph:.1f} deg)'
    if k=='2003HG57': s+=f'  measured sep 13200 km = {13200/km:.2f}"'
    if k=='2016BP81': s+=f'  measured sep 11300 km = {11300/km:.2f}"'
    if k=='2011JY31': s+=f'  sep 199 km = {199/km:.4f}"'
    print(s)
