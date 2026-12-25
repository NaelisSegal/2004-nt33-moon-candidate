"""picture and four-quadrant check of the light beside one object at the gas wavelength"""
import sys; sys.path.insert(0,'src'); from comb import *
def quads(c,g,lc=None):
    z=meas(c,g,lc,full=True)
    if not z: return None
    mp=z[2]['map']; k=(c.r>.2)&(c.r<.9)&np.isfinite(mp); H=c.H; q=[]
    for a in (0,1,2,3):
        th=np.degrees(np.arctan2(c.dy,c.dx))%360; j=k&(th>=a*90)&(th<a*90+90); q.append((mp[j]*H[j]).sum()/(H[j]**2).sum())
    return np.array(q),mp
def offs(g,grat): # nearby wrong places for the level and noise
    from series import grid
    q=grid(g,grat); k=mask(q,g,grat)&(abs(q-L0[g])<.5); q=q[k]; st=max(1,len(q)//16); return q[::st]
def obj(fs,g):
    Q=[];S=[];M=[]
    for f in fs:
        c=Cube(f); a=quads(c,g); 
        if a is None: continue
        W=[x for l in offs(g,c.grat) if (x:=quads(c,g,l)) is not None]; w=np.array([x[0] for x in W]); mw=np.nanmedian([x[1] for x in W],0)
        Q.append(a[0]-np.median(w,0)); S.append(np.maximum(w.std(0),1e-12)); M.append((c.dx,c.dy,a[1]-mw))
    Q,S=np.array(Q),np.array(S); return (Q/S**2).sum(0)/(1/S**2).sum(0)/np.sqrt(1/(1/S**2).sum(0)),Q/S,M
if __name__=='__main__':
    G=json.load(open('results/geom.json')); t,gr,g=sys.argv[1:4]; fs=[v['path'] for v in G.values() if v['t']==t and v['grat']==gr]
    z,e,M=obj(fs,g); print(t,gr,g,'quadrant strengths (upper right, upper left, lower left, lower right)',np.round(z,1)); print(np.round(e,1))
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,len(M),figsize=(4*len(M),4),squeeze=False)
    for a,(x,y,m) in zip(ax[0],M): v=np.nanpercentile(abs(m),97); a.scatter(x,y,c=m,cmap='RdBu_r',vmin=-v,vmax=v,marker='s',s=95); a.plot(0,0,'k+'); a.set_aspect('equal')
    plt.suptitle(f'{t} {g} light left beside the object (arcsec)'); plt.tight_layout(); plt.savefig(f'results/map_{t}_{gr}_{g}.png',dpi=60)
