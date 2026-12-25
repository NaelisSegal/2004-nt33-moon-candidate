"""the repo's direction rule, unchanged: 4 exposures, all within 10 deg of mean; strict: every separation >= 0.225\""""
import csv,collections,sys,numpy as np
v=collections.OrderedDict()
for r in csv.DictReader(open(sys.argv[1])): v.setdefault((r['object'],r['exposure'][:13]),[]).append((r['exposure'],[float(r[k]) for k in('sep_arcsec','PA_deg','flux_ratio','wide_sep_arcsec','wide_PA_deg','wide_flux_ratio')]))
for (o,vis),R in sorted(v.items()):
    R=np.array([x[1] for x in sorted(R)]); a=np.radians(R[:,1])
    if not np.isfinite(R).all(): print(o,vis,'FIT FAILED',len(R)); continue
    m=np.arctan2(np.sin(a).mean(),np.cos(a).mean()); s=np.degrees(abs(np.angle(np.exp(1j*(a-m))))).max(); ok=len(R)==4 and s<=10; st=ok and (R[:,0]>=.225).all()
    print(f"{o:10s} {vis} n{len(R)} PA {' '.join('%3.0f'%x for x in R[:,1])} dev {s:4.0f} sep {' '.join('%.2f'%x for x in R[:,0])} ratio {' '.join('%2.0f%%'%(100*x) for x in R[:,2])} | wide PA {' '.join('%3.0f'%x for x in R[:,4])} sep {' '.join('%.2f'%x for x in R[:,3])} ratio {' '.join('%2.0f'%(100*x) for x in R[:,5])} -> {'STRICT' if st else 'pass' if ok else 'n/a' if len(R)!=4 else 'no'}")
