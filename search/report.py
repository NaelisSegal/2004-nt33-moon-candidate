import sys; sys.path.insert(0,'.'); import pickle,numpy as np
R=pickle.load(open('out/v2find.pkl','rb')); DEV=('VP113','QV89','OS394','RA109','Alicanto','SL102','Sedna','Lempo','MorsSomnus','QY297','Gonggong'); np_=0;nn=0
for r in sorted(R,key=lambda r:(r[0] in DEV,r[0])):
    P=[p for p in r[2] if p['ok']]; N=[p for p in r[3] if p['ok']]; np_+=len(P);nn+=len(N)
    for i,p in enumerate(P): left=any(np.hypot(p['x']-q['x'],p['y']-q['y'])<.35 for q in P[:i]); print(f"{'seen ' if r[0] in DEV else 'NEW  '}{r[0]:12s} {r[10]} frames {r[9]} x {p['x']:+.2f} y {p['y']:+.2f} dist {p['r']:.2f} sn {p['sn']:.1f} fainter {p['dm']:.2f} per {p['per']} chi {p['chi']:.1f} col {p['col'][0]:.0f}/{p['col'][1]:.0f}{' leftover' if left else ''}")
    for p in N: print(f"     {r[0]:12s} NEGATIVE dist {p['r']:.2f} sn {p['sn']:.1f} fainter {p['dm']:.2f} per {p['per']} chi {p['chi']:.1f}")
print(len(R),'objects;',np_,'spots;',nn,'negative-image spots; scrambled alarms',sum(x>0 for r in R for x in r[5]),'of',3*len(R))
