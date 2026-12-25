import sys; sys.argv=['x','0','99']; src=open('orbit.py').read(); exec(src[:src.index('keep=[]')]); import glob
K=np.vstack([np.load(f) for f in glob.glob('orb_0_*.npy')]); print('orbits',len(K)); f=rng.uniform(.09,.14,len(K)); L=np.exp(lnL(0,K[:,5],K[:,6],f)+lnL(1,K[:,7],K[:,8],f)); w=L/L.sum(); print('NT33 both %.1f, June %.0f, effective orbits %.0f'%(L.mean(),np.exp(lnL(0,K[:,5],K[:,6],f)).mean(),1/(w**2).sum())); s=rng.choice(len(K),4000,p=w); print('period',np.percentile(K[s,0],[5,16,50,84,95]).round(1),'dist',np.percentile(K[s,1],[16,50,84]).round(-1),'density',np.percentile(K[s,3],[16,50,84]).round(-1),'edge-on within',(90-np.percentile(K[s,4],[84,50,16])).round(0)); print('one sum per 5 days of period:',np.histogram(K[s,0],bins=np.arange(5,75,5))[0].tolist())
real={k:list(Gm[k]) for k in Gm}; F={k:pickle.load(open(f'final_{d}.pkl','rb')) for k,d in ((0,'2009-06-24'),(1,'2009-08-06'))}; bn=list(F[0])
def draw(dj,da):
    for k,dd in ((0,dj),(1,da)):
        j=rng.integers(8) if dd else 0; o=[]; mm=rng.integers(40)
        for i,b in enumerate(bn):
            z=np.array(F[k][b]['fake'][0]); q=np.array(F[k][b]['fake'][dd]); m=mm if not dd else rng.choice(np.arange(40)[np.arange(40)%8==j]); o.append((q[m]-z.mean(0),real[k][i][1],real[k][i][2]))
        Gm[k]=o
sub=rng.choice(len(K),min(1500,len(K)),replace=False)
_d=draw
def bf(): return np.exp(np.clip(lnL(0,K[sub,5],K[sub,6],f[sub])+lnL(1,K[sub,7],K[sub,8],f[sub]),-700,60)).mean()
r=np.array([(draw(0,0),bf())[1] for _ in range(1500)]); print('no-moon fakes: median ratio %.2f; at least %.0f in %d of 1500; above 1 in %d'%(np.median(r),L.mean(),(r>=L.mean()).sum(),(r>1).sum()))
r=np.array([(draw(.25,0),bf())[1] for _ in range(20)]); print('planted 0.25 in June (any direction), none in August: median %.1f, at least NT33 in %d of 400'%(np.median(r),(r>=L.mean()).sum()))
