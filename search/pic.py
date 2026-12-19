# no glare model: each raw picture minus itself turned by 180 degrees
import v2,inspect; from v2 import *; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
def go(fs,g=False):
    fr=[frame(f) for f in fs]; c=lock(fr); Z=[]
    for o in fr:
        a=np.nanmean(o.im[1:5],0); a=a-np.nanmedian(a); z=samp(o,a,c); z=z/np.nanmax(np.where(RR<.15,z,np.nan)); Z.append(z-z[::-1,::-1])
    return Z
man=json.load(open('manifest.json')); pk=lambda t:sorted('data/'+r[2] for r in man if r[0]==t)
rows=[('2004 NT33, Dec 2022',go(pk('2004NT33')))]+[(t,go(pk(t))) for t in ('2003UY413','2003MW12','2005CC79')]
src=inspect.getsource(v2.prep1).replace("'cache/'","'cache_g/'"); exec(src,v2.__dict__); v2.B[:]=[(2.9,3.2),(3.2,3.5),(3.5,3.8),(3.8,4.1),(4.3,4.6),(4.6,5.0)]
rows+=[('2004 NT33, Nov 2024',go(sorted(glob.glob('data/jw04627002001_*nrs1_s3d.fits')))),('comparison 1',go(sorted(glob.glob('data/jw04627004001_*nrs1_s3d.fits')))),('comparison 2',go(sorted(glob.glob('data/jw04627005001_*nrs1_s3d.fits'))))]
fig,ax=plt.subplots(len(rows),5,figsize=(13,2.6*len(rows)))
for a,(n,Z) in zip(ax,rows):
    for b,z,k in zip(a,[np.nanmedian(Z,0)]+Z,['all',1,2,3,4]): b.imshow(z,origin='lower',extent=[-2.625,2.625]*2,cmap='gray',vmin=-.12,vmax=.12); b.set_xlim(-.8,.8);b.set_ylim(-.8,.8); b.set_title(f'{n} {k}',fontsize=8)
plt.tight_layout(); plt.savefig('out/nt33.png',dpi=60)
