import requests,os,json,bz2,time
from concurrent.futures import ThreadPoolExecutor
j=requests.get('https://archive.gemini.edu/jsonsummary/object=2004 NT33',timeout=60).json(); json.dump(j,open('list.json','w'))
def g(x):
    o='raw/'+x['name']
    if os.path.exists(o): return 'had'
    for t in range(4):
        try:
            r=requests.get('https://archive.gemini.edu/file/'+x['name'],timeout=90)
            if r.ok:
                b=r.content; b=bz2.decompress(b) if b[:3]==b'BZh' else b
                if b[:6]==b'SIMPLE': open(o,'wb').write(b); return 'ok'
        except Exception: pass
        time.sleep(3)
    return 'fail'
with ThreadPoolExecutor(4) as e: R=list(e.map(g,sorted(j,key=lambda x:x['name'])))
print({k:R.count(k) for k in set(R)})
