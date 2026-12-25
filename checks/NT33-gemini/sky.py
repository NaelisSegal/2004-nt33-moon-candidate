import sys; from stack import *; from shape import bg,rr
day,b,seed=sys.argv[1],sys.argv[2],int(sys.argv[3]); R,q=mk(day); rng=np.random.default_rng(seed); S=[r for r in R if r['band']==b and r['she'].max()<.3]; T=[r['t'] for r in S]; O=[]; 
import time; t0=time.time()
while len(O)<70 and time.time()-t0<70:
    x,y=rng.uniform(80,944,2)
    if min(np.hypot(q[:,0]-x,q[:,1]-y))<30: continue
    C=[cut(r,x,y,move=True) for r in S]
    if any(c is None for c in C): continue
    m=bg(np.mean(C,0)); g=G(m,1)
    if g[rr<9].max()>4.5*1.48*np.median(abs(g[rr>9])): continue
    O.append(np.array(C,'f4'))
pickle.dump(dict(t=T,sky=np.array(O)),open(f'sky_{day}_{b}.pkl','wb')); print(day,b,len(O))
