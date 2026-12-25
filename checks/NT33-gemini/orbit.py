import numpy as np,pickle,requests,sys
rng=np.random.default_rng(int(sys.argv[2])); emax=float(sys.argv[1]); AU=1.495978707e8; day=86400.
ep=[('2009-06-24 13:22',),('2009-08-06 11:07',),('2022-12-06 12:00',),('2024-11-07 12:00',)]; geo=[]
import os
for _k in range(5):
  t=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params={'format':'text','COMMAND':"'444030;'",'EPHEM_TYPE':"'OBSERVER'",'CENTER':"'500@399'",'TLIST':' '.join(f"'{e[0]}'" for e in ep),'TLIST_TYPE':"'CAL'",'QUANTITIES':"'1,20'",'ANG_FORMAT':"'DEG'",'CSV_FORMAT':"'YES'",'CAL_FORMAT':"'JD'"},timeout=40).text
  if '$$SOE' in t: break
  __import__('time').sleep(3)
for l in t.split('$$SOE')[1].split('$$EOE')[0].strip().splitlines(): p=[x.strip() for x in l.split(',')]; geo.append((float(p[0]),float(p[3]),float(p[4]),float(p[5])))
T=np.array([g[0] for g in geo]); ED=[39.72 if i==2 else 39.50 if i==3 else g[3] for i,g in enumerate(geo)]
if sys.argv[2]=='1': print([tuple(np.round(g,4)) for g in geo])
def en(ra,de): a,d=np.radians(ra),np.radians(de); return np.array([-np.sin(a),np.cos(a),0]),np.array([-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)])
B=[en(g[1],g[2]) for g in geo]; pol=lambda s,p:np.array([s*np.sin(np.radians(p)),s*np.cos(np.radians(p))]); W={2:pol(.254,184.),3:pol(.224,21.)}
# Gemini likelihood from the measured shape matrices, in x (west), y (north)
def gem(dayname):
    E=pickle.load(open(f'final_{dayname}.pkl','rb')); o=[]
    for b in E:
        z=np.array(E[b]['fake'][0]); s=1.48*np.median(abs(z-np.median(z,0)),0); z=z[(abs(z-np.median(z,0))<4*s).all(1)]; u=np.concatenate([np.array(E[b]['fake'][d])[:,:2].sum(1)-z.mean(0)[:2].sum() for d in (.25,.3)]).reshape(2,-1); g=np.mean([np.median(u[0])/(.0957*.0625),np.median(u[1])/(.0957*.09)]); o.append((E[b]['d']-z.mean(0),np.linalg.inv(np.cov(z.T)),g))
    return o
Gm={0:gem('2009-06-24'),1:gem('2009-08-06')}
def lnL(k,E_,N_,f,rot=0.):
    a=np.radians(rot); e=E_*np.cos(a)+N_*np.sin(a); n=-E_*np.sin(a)+N_*np.cos(a); x=-e; q=f/(1+f)**2; m=np.stack([x*x,n*n,x*n],-1)*q[:,None]; s=0
    for v,Ci,g in Gm[k]: r=v-g*m; s=s-.5*np.einsum('ij,jk,ik->i',r,Ci,r)+.5*v@Ci@v
    return s
keep=[]; tot=0
for _ in range(24):
    n=1_000_000; tot+=n; a=np.exp(rng.uniform(np.log(4000),np.log(20000),n)); D=np.clip(rng.normal(423,80,n),200,700); rho=rng.uniform(400,2500,n); GM=6.6743e-20*rho*np.pi/6*(D*1e3)**3; P=2*np.pi*np.sqrt(a**3/GM)/day; e=rng.uniform(0,emax,n) if emax else np.zeros(n)
    z=rng.normal(size=(n,3)); z/=np.linalg.norm(z,axis=1)[:,None]; h=rng.normal(size=(n,3)); h-=(h*z).sum(1)[:,None]*z; h/=np.linalg.norm(h,axis=1)[:,None]; y=np.cross(z,h); M0=rng.uniform(0,2*np.pi,n)
    def pos(i,idx):
        M=(M0[idx]+2*np.pi*(T[i]-T[2])/P[idx])%(2*np.pi); E=M.copy(); ee=e[idx]
        for _ in range(12): E=E-(E-ee*np.sin(E)-M)/(1-ee*np.cos(E))
        r=a[idx,None]*((np.cos(E)-ee)[:,None]*h[idx]+(np.sqrt(1-ee**2)*np.sin(E))[:,None]*y[idx]); s=206264.8/(ED[i]*AU); return r@B[i][0]*s,r@B[i][1]*s
    idx=np.arange(n)
    for i in (2,3):
        x,w=pos(i,idx); c=((x-W[i][0])**2+(w-W[i][1])**2)/.02**2; idx=idx[rng.random(len(idx))<np.exp(-.5*c)]
    if len(idx): j=pos(0,idx); g=pos(1,idx); sini=np.degrees(np.arccos(np.clip(abs(z[idx]@np.cross(*B[2])),0,1))); keep.append(np.c_[P[idx],a[idx],e[idx],rho[idx],sini,j[0],j[1],g[0],g[1]])
K=np.vstack(keep); np.save(f'orb_{sys.argv[1]}_{sys.argv[2]}.npy',K); pickle.dump(None,open('orb.ok','wb'))
