from red import *; import pickle
from scipy.optimize import least_squares
PS=.1171
def peaks(r,n=9):
    g=G(r['im'],1.2); s=1.48*np.median(abs(g[60:-60:2,60:-60:2]))+1e-9; P=np.argwhere((g==maximum_filter(g,13))&(g>n*s)); o=[]
    for y,x in P:
        if 25<x<999 and 25<y<999 and not r['bad'][y-6:y+7,x-6:x+7].any():
            c=r['im'][y-6:y+7,x-6:x+7]; yy,xx=np.indices(c.shape); w=np.exp(-((xx-6)**2+(yy-6)**2)/18)*np.clip(c,0,None); o.append((x-6+(w*xx).sum()/w.sum(),y-6+(w*yy).sum()/w.sum(),c.sum(),c.max()))
    return np.array(o).reshape(-1,4)
def align(S):
    """shift of every picture against the middle one, from the stars"""
    for r in S: r['p']=peaks(r)
    print('no sources in',[(r['f'][-9:-5],r['band'],int(r['bad'].sum())) for r in S if len(r['p'])<8]); S[:]=[r for r in S if len(r['p'])>=8]; ref=S[len(S)//2]['p']; ref=ref[np.argsort(-ref[:,2])][:25]
    w0=S[len(S)//2]['w']
    for r in S:
        q=r['p'][np.argsort(-r['p'][:,2])][:25]; dx=(q[:,0][:,None]-ref[None,:,0]).ravel(); dy=(q[:,1][:,None]-ref[None,:,1]).ravel(); n=[((abs(dx-a)<2)&(abs(dy-b)<2)).sum() for a,b in zip(dx,dy)]; j=int(np.argmax(n)); k=(abs(dx-dx[j])<2)&(abs(dy-dy[j])<2); r['sh']=(np.median(dx[k]),np.median(dy[k])); r['nst']=int(k.sum())
if __name__=='__main__':
    for day in EPH:
        R=sorted(pickle.load(open(f'cache_{day}.pkl','rb')),key=lambda r:r['t']); align(R); t=np.array([r['t'] for r in R]); T0=t.mean(); _,_,de,mr,md=EPH[day]; vx,vy=-mr*24/PS,md*24/PS  # east is to the left
        print(day,'pictures',len(R),'matched stars',min(r['nst'] for r in R),'-',max(r['nst'] for r in R),'span h %.2f'%((t[-1]-t[0])*24),'expected drift px %.1f %.1f'%(vx*(t[-1]-t[0]),vy*(t[-1]-t[0])))
        A=np.vstack([np.c_[r['p'][:,0]-r['sh'][0],r['p'][:,1]-r['sh'][1],r['p'][:,2],np.full(len(r['p']),r['t']),np.full(len(r['p']),i)] for i,r in enumerate(R)]); mx,my=A[:,0]-vx*(A[:,3]-T0),A[:,1]-vy*(A[:,3]-T0); best=[]
        for a,b in zip(mx,my):
            k=(np.hypot(mx-a,my-b)<1.5); f=(np.hypot(A[:,0]-A[k][:,0].mean(),A[:,1]-A[k][:,1].mean())<1.5); best.append((len(set(A[k][:,4])),round(mx[k].mean(),1),round(my[k].mean(),1),len(set(A[f][:,4])),round(np.median(A[k][:,2]))))
        for z in sorted(set(best),reverse=True)[:400]:
            if z[0]-z[3]>=6: print('   follows NT33 motion in %d pictures at x,y %.1f %.1f (standing still: %d), flux %d'%z)
