import sys,os
H=os.path.dirname(os.path.abspath(__file__)); D=H+'/../checks/NT33-glare'; sys.dont_write_bytecode=True
sys.path.insert(0,D); os.chdir(D)
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from empirical import align
d=dict(np.load('images.npz'))
def go(yr,name):
    p=f'{yr}_3.35_'; A=[]
    pa=lambda n: float(d[f'{yr}_{n}_PA'])
    for k in d:
        if k.startswith(p):
            r=k[len(p):]
            if r in(name,'2004NT33'): continue
            x,y,t,ref=align(d[p+name],pa(name),d[p+r],pa(r)); A.append(t-ref)
    return x/10,y/10,t,np.median(A,0)
rows=[('2004 NT33\nDecember 2022',*go(2022,'2004NT33'),184.4,.254),
      ('2004 NT33\nNovember 2024',*go(2024,'2004NT33'),20.6,.224),
      ('A different object\nfor comparison\n(2002 XV93, 2022)',*go(2022,'2002XV93'),None,None)]
plt.rcParams['font.family']=['Helvetica','Arial','DejaVu Sans']
f,ax=plt.subplots(3,2,figsize=(9,11.6),gridspec_kw=dict(left=.27,right=.97,top=.9,bottom=.03,wspace=.05,hspace=.06))
for i,(lab,x,y,t,r,pa,s) in enumerate(rows):
    X=np.append(x[0]+.05,x[0,-1]-.05); Y=np.append(y[:,0]-.05,y[-1,0]+.05)
    ax[i,0].pcolormesh(X,Y,np.clip(t,0,1)**.5,cmap='gray',vmin=0,vmax=1)
    ax[i,1].pcolormesh(X,Y,r,cmap='gray',vmin=-.03,vmax=.13)
    for a in ax[i]:
        a.set_xlim(.65,-.65);a.set_ylim(-.65,.65);a.set_aspect('equal');a.set_xticks([]);a.set_yticks([])
    if pa:
        q=np.deg2rad(pa); ex,ny=s*np.sin(q),s*np.cos(q); sg=np.sign(ny)
        for a in ax[i]: a.annotate('possible moon',(ex-.1,ny),(-.12,ny+sg*.2),color='#ffb000',fontsize=11.5,ha='left',va='center',arrowprops=dict(arrowstyle='->',color='#ffb000',lw=1.6))
    else: ax[i,1].text(0,-.5,'no second spot',color='#ffb000',fontsize=12,ha='center')
    f.text(.02,ax[i,0].get_position().y0+ax[i,0].get_position().height/2,lab,fontsize=14,va='center')
ax[0,0].set_title('What Webb saw',fontsize=15,pad=9); ax[0,1].set_title('With the main object removed',fontsize=15,pad=9)
f.text(.02,.955,'The possible moon of 2004 NT33',fontsize=21,weight='bold')
o=H+'/nt33-simple.png'; plt.savefig(o,dpi=130)
