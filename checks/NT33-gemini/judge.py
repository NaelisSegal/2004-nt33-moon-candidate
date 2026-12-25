import pickle,numpy as np; W={'J':1,'H2O':1,'CH4':1}; ds=(0,.15,.2,.25,.3)
def test(v,C,gain):
    """best stretched direction: amplitude in arcsec^2 along pa, with sigma"""
    best=(0,0,0)
    Ci={b:np.linalg.inv(C[b]) for b in C}
    for pa in range(0,180,3):
        a=np.radians(pa); n=np.array([np.cos(a)**2,np.sin(a)**2,np.cos(a)*np.sin(a)]); den=sum(gain[b]**2*n@Ci[b]@n for b in C); num=sum(gain[b]*n@Ci[b]@v[b] for b in C); A=num/den; s=num/np.sqrt(den)
        if s>best[1]: best=(A,s,pa)
    return best
for day in ('2009-06-24','2009-08-06'):
    E=pickle.load(open(f'final_{day}.pkl','rb')); C={};gain={};off={}
    for b in E:
        z=np.array(E[b]['fake'][0]); k=(abs(z-np.median(z,0))<4*1.48*np.median(abs(z-np.median(z,0)),0)).all(1); z=z[k]; off[b]=z.mean(0); C[b]=np.cov(z.T); g=[]
        for dd in (.25,.3): u=np.array(E[b]['fake'][dd]); g.append((np.median(u[:,0]+u[:,1])-off[b][:2].sum())/(.12/1.12**2*dd**2))
        gain[b]=np.mean(g)
    v={b:E[b]['d']-off[b] for b in E}; A,s,pa=test(v,C,gain); print('==',day,'response',{b:round(gain[b],2) for b in gain}); 
    for b in E: print('  ',b,'NT33 minus local stars',v[b].round(4),'+-',np.sqrt(np.diag(C[b])).round(4))
    print('   NT33: best stretch %.4f arcsec^2, %.1f sigma, angle %d (0.25 arcsec moon would give %.4f)'%(A,s,pa,.0957*.0625))
    J=range(40); 
    for dd in ds:
        r=np.array([test({b:np.array(E[b]['fake'][dd][j])-off[b] for b in E},C,gain) for j in J]); print('   planted at %.2f: median %.1f sigma, over 4 sigma %d of 40, larger than NT33 %d of 40'%(dd,np.median(r[:,1]),(r[:,1]>4).sum(),(r[:,1]>s).sum()))
