from v2f import *; import multiprocessing as mp,time
FK=mp.get_context('fork'); USE=False; EX=['Lempo','MorsSomnus','QY297','Gonggong']
rG=RR.ravel()
def toinst(m,pa):  # sky map -> instrument frame map
    t=np.radians(pa); X,Y=GX,GY; x=X*np.cos(t)-Y*np.sin(t); y=X*np.sin(t)+Y*np.cos(t); a=m.reshape(GX.shape); ok=np.isfinite(a); P=[(y+2.6)/GS,(x+2.6)/GS]; z=map_coordinates(np.where(ok,a,0),P,order=1,cval=0); g=map_coordinates(ok*1.,P,order=1,cval=0); z[g<.95]=np.nan; return z.ravel()
def tosky(m,pa): return toinst(m,-pa)
NM=0
def resmaps(t):
    c=S[t][0][:2]; out=[]
    for i,o in enumerate(L[t]):
        Bs=basis(*[np.array(v) for v in phase(o,c)],True); j=S[t][0][2+2*i:4+2*i]; row=[]
        for b in range(NB): r=(o.im[b]-S[t][2][i,b]-S[t][1][i,b]*kev(KS0[b],o.X-c[0]-j[0],o.Y-c[1]-j[1],o.pa,Bs))/S[t][1][i,b]; row.append(toinst(samp(o,r,(c[0]+j[0],c[1]+j[1])).ravel(),o.pa).astype('f4'))
        out.append(row)
    return np.array(out)
def modes(t,k):
    if k==0: return None
    out=[]; names=[u for u in good if u!=t and u not in EX]; near=rG<1.05
    for b in range(NB):
        A=np.concatenate([RM[u][:,b] for u in names]); A=A[:,near]; ok=np.isfinite(A).mean(1)>.97; A=np.nan_to_num(A[ok]); far=rG[near]>.6; n=1.4826*np.median(abs(A[:,far]),1); A=A[n<=np.quantile(n,.7)]; s=1.4826*np.median(abs(A-np.median(A,0)),0)+1e-5; A=np.clip(A,-4*s,4*s); _,_,vt=np.linalg.svd(A,full_matrices=False); Z=np.zeros((k,rG.size)); Z[:,near]=vt[:k]; out.append(Z.reshape(k,*GX.shape))
    return out
def stage1(t):
    refs=[(L[g],S[g][0][:2],S[g][1],S[g][2]) for g in good if g!=t]; KS=[spl(build(refs,b,USE,K[b])) if t in good else spl(K[b]) for b in range(NB)]; ft=fitobj(L[t],KS,S[t][0][:2]); s=Search(L[t],KS,ft,modes(t,NM)); im=[o.im for o in L[t]]; C,V,st,sg=s.maps(s.amps(im)); return t,KS,ft,toinst(st,L[t][0].pa),toinst(sg,L[t][0].pa)
def bias(t):
    o=[u for u in ST if u!=t and u not in EX and ST[u][1][3]<2*np.median([ST[v][1][3] for v in ST])]; A=np.array([ST[u][2] for u in o]); G=np.array([ST[u][3] for u in o]); dep=np.nanmedian(G[:,(rG>.5)&(rG<1.)],1); k=dep<=np.quantile(dep,.7); A=A[k]; m=np.nanmedian(A,0); s=1.4826*np.nanmedian(abs(A-m),0)*1.1
    q=np.isfinite(A).sum(0)<6; m[q]=0; s[q]=0; s=np.sqrt(gaussian_filter(np.nan_to_num(s).reshape(GX.shape)**2,1.)).ravel(); return np.nan_to_num(tosky(m,L[t][0].pa)),np.nan_to_num(tosky(s,L[t][0].pa))
class Final(Search):
    def setbias(s,t): s.bm,s.bs=bias(t)
    def maps(s,R,bands=range(NB)):
        sc=getattr(s,'sign',1); C,V,st,sg=Search.maps(s,R,bands); C=C-sc*s.bm; n=len(s.fr)
        for i in range(n): V[i]=ring(C[i],rG)
        g=np.isfinite(C)&np.isfinite(V); w=np.where(g,1/V**2,0); st=np.where(g.sum(0)>=min(3,n),(w*np.where(g,C,0)).sum(0)/np.maximum(w.sum(0),1e-30),np.nan); sg=np.sqrt(np.maximum(ring(st,rG),1/np.sqrt(np.maximum(w.sum(0),1e-30))*.8)**2+np.where(rG<1.2,s.bs,0)**2); return C,np.sqrt(V**2+np.where(rG<1.2,s.bs,0)**2),st,sg
def depth(s,im):
    sg=s.maps(s.amps(im))[3]; return [round(float(-2.5*np.log10(5*np.nanmedian(sg[abs(rG-r)<.04]))),2) for r in (.2,.25,.3,.4,.5,.7,1.,1.4)]
def scram(s,im,seed):
    """wrong alignment: each frame's leftover map is shifted or turned differently, so nothing real can line up"""
    rng=np.random.default_rng(seed); C,V,_,_=s.maps(s.amps(im)); n=len(C); D=[];W=[]
    for i in range(n):
        a=C[i].reshape(GX.shape); v=V[i].reshape(GX.shape); k=(i+seed)%4; D.append(np.rot90(a,k).ravel()); W.append(np.rot90(v,k).ravel())
    C,V=np.array(D),np.array(W); g=np.isfinite(C)&np.isfinite(V); w=np.where(g,1/V**2,0); st=np.where(g.sum(0)>=min(3,n),(w*np.where(g,C,0)).sum(0)/np.maximum(w.sum(0),1e-30),np.nan); sg=np.maximum(ring(st,rG),1/np.sqrt(np.maximum(w.sum(0),1e-30))); sn=np.where(rG>=.2,st/sg,np.nan); out=0
    for k in np.where(sn>=5)[0]:
        h,chi,m=check(C,V,k)
        if h>=(3 if m>=4 else m) and chi<5: out=max(out,float(sn[k]))
    return out
def stage2(t):
    _,ft,_,_=ST[t]; s=Final(L[t],KSS[t],ft,modes(t,NM)); s.setbias(t); im=[o.im for o in L[t]]; s.sign=1; P=find(s,im); s.sign=-1; N=find(s,im,-1); s.sign=1; return t,ft[3],P,N,depth(s,im),[scram(s,im,k) for k in (1,2,3)],(s.A[:,1:5].mean())
def load(rounds=4,use=False):
    global L,S,K,good,ST,KSS,USE
    USE=use; O=objects(); nm=[t for t in O if len(O[t])>=2]; L,S,K,good=library(O,nm,rounds,use,EX)
    KS0=[spl(k) for k in K]; globals().update(KS0=KS0)
    with ProcessPoolExecutor(5,mp_context=FK) as X: globals().update(RM=dict(zip(nm,X.map(resmaps,nm))))
    return finish(nm)
def finish(nm):
    global ST,KSS
    with ProcessPoolExecutor(5,mp_context=FK) as X: r=list(X.map(stage1,nm))
    ST={x[0]:(None,x[2],x[3],x[4]) for x in r}; KSS={x[0]:x[1] for x in r}; return nm
def show(res,names=None):
    for t,q,P,N,d,sc,a in res:
        if names and t not in names: continue
        print(f'{t}: misfit {q:.4f} depth .2-1.4 {d} scrambled max {np.round(sc,1).tolist()}')
        for nm_,Z in (('FOUND',P),('negative',N)):
            for c in Z: print(f"   {nm_} x {c['x']:+.2f} y {c['y']:+.2f} dist {c['r']:.2f} sn {c['sn']:.1f} fainter {c['dm']:.2f} frames {c['per']} chi {c['chi']:.1f} blue/red {c['col'][0]:.1f}/{c['col'][1]:.1f} {'ok' if c['ok'] else 'fails colour'}")
if __name__=='__main__':
    nm=load(4,False)
    for NM in [int(x) for x in sys.argv[1].split(',')]:
        if NM!=int(sys.argv[1].split(',')[0]) or True: finish(nm)
        dev=[t for t in nm if t in DEV]
        with ProcessPoolExecutor(5,mp_context=FK) as X: res=list(X.map(stage2,dev))
        print('\n##### glare-variation terms:',NM); show(res,DEV); print('median depth over the 7 targets',np.round(np.median([r[4] for r in res if r[0] in list(DEV)[:7]],0),2))
        s=Final(L['Gonggong'],KSS['Gonggong'],ST['Gonggong'][1],modes('Gonggong',NM)); s.setbias('Gonggong'); im=[o.im for o in L['Gonggong']]; C,V,st,sg=s.maps(s.amps(im)); q=np.where(np.hypot(GX.ravel()+.24,GY.ravel()+.20)<.08)[0]; k=q[np.nanargmax((st/sg)[q])]; print(f'Gonggong moon spot: best {st[k]/sg[k]:.1f} sigma at {GX.ravel()[k]:.2f},{GY.ravel()[k]:.2f}; {-2.5*np.log10(max(st[k],1e-9)):.2f} fainter; frames',np.round(C[:,k]/V[:,k],1),flush=True)
