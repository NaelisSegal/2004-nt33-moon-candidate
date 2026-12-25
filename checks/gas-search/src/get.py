import requests,sys,os
from concurrent.futures import ThreadPoolExecutor
def g(n):
    p='data/'+n
    if os.path.exists(p): return n,'have'
    try:
      with requests.get('https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:JWST/product/'+n,timeout=280,stream=True) as r:
        if not r.ok: return n,f'FAILED {r.status_code}'
        with open(p+'.part','wb') as f:
            for c in r.iter_content(1<<20): f.write(c)
    except Exception as e: return n,repr(e)[:80]
    if open(p+'.part','rb').read(6)!=b'SIMPLE': os.remove(p+'.part'); return n,'not fits'
    os.replace(p+'.part',p); return n,f'{os.path.getsize(p)/1e6:.0f} MB'
with ThreadPoolExecutor(3) as e:
    for x in e.map(g,sys.argv[1:]): print(*x,flush=True)
