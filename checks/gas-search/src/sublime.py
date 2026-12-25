"""how fast would bare CO2, CH4, CO ice evaporate at each distance? Vapour pressures: Fray & Schmitt 2009. Energy balance incl. evaporation cooling."""
import numpy as np
from scipy.optimize import brentq
V={'CO2':((1.476e1,-2.571e3,-7.781e4,4.325e6,-1.207e8,1.350e9),44,27e3),'CH4':((1.051e1,-1.110e3,-4.341e3,1.035e5,-7.910e5),16,9.7e3),'CO':((1.043e1,-7.213e2,-1.074e4,2.341e5,-2.392e6,9.478e6),28,8.2e3)}
k=1.380649e-23; mp=1.6605e-27; NA=6.022e23
def P(g,T):
    # the published fits are not valid far below their range: continue them as exp(-L/RT) from 40 K (CO2) or 21 K
    T0=40. if g=='CO2' else 21.; t=max(T,T0); x=sum(a/t**i for i,a in enumerate(V[g][0])); return 1e5*np.exp(x-(V[g][2]/8.314)*(1/T-1/t))
def Z(g,T): return P(g,T)/np.sqrt(2*np.pi*V[g][1]*mp*k*T)      # molecules/m2/s into vacuum
def T(g,r,c,on=True,A=.03,e=.9): return brentq(lambda T:1361*(1-A)*c/r**2-e*5.67e-8*T**4-(Z(g,T)*V[g][2]/NA if on else 0),3,400)
if __name__=='__main__':
    print('check: CO2 at 100 K %.3g Pa (tables about 0.014), CH4 at 60 K %.3g (triple-point scaling gives 16), CO at 40 K %.3g (scaling gives 0.6)'%(P('CO2',100),P('CH4',60),P('CO',40)))
    print('dark dust-covered body, 100 km across, ALL its sunlit face bare ice; molecules/s. "avg"= rate at quarter-sunlight mean temperature')
    print('r au  T_noon T_mean |'+'|'.join(f' {g}: noon /m2/s   whole face /s   area for 1e26/s km2 ' for g in V))
    for r in (5,8,10,12,15,20,25,30,40,50):
        s=f'{r:4d}  {T("CO2",r,1,0):5.1f}  {T("CO2",r,.25,0):5.1f} |'
        for g in V:
            c=np.linspace(.02,1,50); q=np.array([Z(g,T(g,r,x)) for x in c]); tot=2*np.pi*(5e4)**2*np.trapezoid(q,c); s+=f'   {q[-1]:.1e}    {tot:.1e}    {1e26/q[-1]/1e6:.1e}   |'
        print(s)
