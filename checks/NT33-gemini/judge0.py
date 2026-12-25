import pickle,numpy as np; W={'J':1,'H2O':1,'CH4':1}; ds=(0,.15,.2,.25,.3)
def test(v,C,gain):
    """best stretched direction: amplitude in arcsec^2 along pa, with sigma"""
    best=(0,0,0)
    Ci={b:np.linalg.inv(C[b]) for b in C}
    for pa in range(0,180,3):
        a=np.radians(pa); n=np.array([np.cos(a)**2,np.sin(a)**2,np.cos(a)*np.sin(a)]); den=sum(gain[b]**2*n@Ci[b]@n for b in C); num=sum(gain[b]*n@Ci[b]@v[b] for b in C); A=num/den; s=num/np.sqrt(den)
        if s>best[1]: best=(A,s,pa)
    return best
