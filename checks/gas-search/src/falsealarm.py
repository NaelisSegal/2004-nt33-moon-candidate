"""same rules at wrong wavelengths, both level treatments, all search objects (PRISM)"""
import sys; sys.path.insert(0,'src'); import comb; from stack import *
o=load('s1')
for g in L0:
    n=a=b=0
    for k,rs in o.items():
        S=[]
        for v in '13': comb.VER=v; S.append(comb.combine(rs,g))
        if S[0] is None or S[1] is None: continue
        q=S[0]['q']; j=np.where(mask(q,g,'PRISM')&(abs(q-L0[g])<NEAR[g])&np.isfinite(S[0]['m']+S[1]['m']))[0]; w=HALF[g]*1.2; last=-9
        for i in j:
            if q[i]-last<w: continue
            last=q[i]; near=[x for x in j if abs(q[x]-q[i])<=TOL[g]]; i2=max(near,key=lambda x:S[0]['m'][x]); n+=1; r=[]
            for s in S:
                e=s['Z'][:,i2]/s['S']; e=e[np.isfinite(e)]; m=len(e); r.append((s['m'][i2]/s['E']) if m>=2 and (e>0).sum()>=(3 if m>=4 else m) else 0)
            a+=min(r)>=3.5; b+=min(r)>=5
    print(f'{g}: {n} wrong-wavelength tries, look closer {a}, candidate {b}; expected look-closers in 98 real tries {98*a/n:.1f}')
