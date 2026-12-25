"""Runs the repo's fits.py functions unchanged on chosen files. usage: strong.py out.csv filelist...   (from moons-23)"""
import sys,os,json,csv
B=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); R=B+'/repo/checks/NT33-known-moons'
os.chdir(R); sys.path[:0]=[R,B+'/repo/checks/NT33-review']
import fits as T   # repo file, unchanged
M=json.load(open(B+'/results/manifest_new.json'))+json.load(open(B+'/repo/search/manifest.json')); T.NAMES.update({m[2][:13]:m[0] for m in M})
from concurrent.futures import ProcessPoolExecutor
if __name__=='__main__':
    os.chdir(B); N=[n for f in sys.argv[2:] for n in open(f).read().split()]; F=[B+'/data/'+n for n in N if os.path.exists(B+'/data/'+n)]; os.chdir(R)
    with ProcessPoolExecutor(5) as ex: rows=list(ex.map(T.one,F))
    with open(B+'/'+sys.argv[1],'w',newline='') as f:
        w=csv.writer(f); w.writerow('object exposure sep_arcsec PA_deg flux_ratio cost_drop wide_sep_arcsec wide_PA_deg wide_flux_ratio wide_cost_drop'.split()); w.writerows([r[:2]+[f'{v:.4f}' for v in r[2:]] for r in rows])
    print(len(rows),'of',len(N))
