import sys,pathlib,requests,concurrent.futures as cf,time
D=pathlib.Path('data'); N=[]
for f in sys.argv[1:]: N+=open(f).read().split()
def get(n):
    p=D/n
    if p.exists() and p.stat().st_size%2880==0: return 0
    for k in range(4):
        try:
            with requests.get('https://mast.stsci.edu/api/v0.1/Download/file',params={'uri':'mast:JWST/product/'+n},stream=True,timeout=90) as r:
                if r.status_code!=200: err=r.status_code; time.sleep(3); continue
                t=p.with_suffix('.part')
                with t.open('wb') as f:
                    for b in r.iter_content(1<<19): f.write(b)
            if t.stat().st_size%2880==0: t.replace(p); return 1
            err='short'
        except Exception as x: err=repr(x)[:80]
        time.sleep(3)
    print('FAILED',n,err,flush=True); return 0
with cf.ThreadPoolExecutor(6) as x: r=list(x.map(get,N))
print('got',sum(r),'present',sum((D/n).exists() for n in N),'of',len(N),flush=True)
