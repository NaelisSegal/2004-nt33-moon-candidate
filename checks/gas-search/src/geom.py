"""distance from Sun and from Earth for every object on its date (JPL Horizons; only object names and dates are sent)"""
import json,re,requests,time,glob,os
from astropy.io import fits
N={'QUAOAR':'50000;','SEDNA':'90377;','CHARIKLO':'10199;','SILA-NUMAN':'79360;','OKYRHOE':'52872;','SALACIA':'120347;','THEREUS':'32532;','MORS-SOMNUS':'341520;','TYPHON':'42355;','HUYA':'38628;','AMYCUS':'55576;','ORCUS':'90482;','VARUNA':'20000;','CHIRON':'2060;','MAKEMAKE':'136472;','HAUMEA':'136108;','ERIS':'136199;','ALICANTO':'474640;',
 '29P':'DES=29P;CAP;NOFRAG','39P':'DES=39P;CAP;NOFRAG','LONEOS':'DES=450P;CAP;NOFRAG','LEMMON':'DES=423P;CAP;NOFRAG','LD2ATLAS':'DES=P/2019 LD2;CAP;NOFRAG','PANSTARRS':'DES=C/2014 OG392;CAP;NOFRAG','C2014UN271':'DES=C/2014 UN271;CAP;NOFRAG'}
def cmd(t):
    t=t.upper().replace('-COPY','')
    if t in N: return N[t]
    m=re.fullmatch(r'(\d{4})([A-Z]{2}\d*)',t); return f'DES={m[1]} {m[2]};'
def hz(t,mjd):
    p=dict(format='text',COMMAND=f"'{cmd(t)}'",OBJ_DATA='NO',MAKE_EPHEM='YES',EPHEM_TYPE='OBSERVER',CENTER="'500@399'",TLIST=f"'{mjd+2400000.5}'",QUANTITIES="'19,20'",CSV_FORMAT='YES')
    x=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params=p,timeout=60).text
    if '$$SOE' not in x: return None,x[:300]
    v=x.split('$$SOE')[1].split('$$EOE')[0].split(','); return float(v[3]),float(v[5])
G=json.load(open('results/geom.json')) if os.path.exists('results/geom.json') else {}
fs=sorted(glob.glob('../moons-23/data/*s3d.fits')+glob.glob('../icy-air/data/*s3d.fits')+glob.glob('data/*s3d.fits'))
for f in fs:
    n=os.path.basename(f)
    if n in G: continue
    h=fits.getheader(f); t=h['TARGPROP'].strip(); G[n]=dict(t=t,path=f,mjd=h.get('EXPSTART') or h.get('EXPMID'),exp=h['EFFEXPTM'],grat=h['GRATING'],prog=h['PROGRAM'])
seen={(g['t'],int(g['mjd'])):(g['r'],g['d']) for g in G.values() if 'r' in g}
for n,g in G.items():
    if 'r' in g: continue
    k=(g['t'],int(g['mjd']))
    if k not in seen:
        a=hz(g['t'],g['mjd']); time.sleep(.3)
        if a[0] is None: print('NO',g['t'],a[1].replace('\n',' ')[:250]); continue
        seen[k]=a
    g['r'],g['d']=seen[k]
json.dump(G,open('results/geom.json','w'),indent=0)
o={}
for g in G.values(): o.setdefault((g['t'],g['grat'],g['prog']),[]).append(g)
for k,v in sorted(o.items(),key=lambda a:a[1][0].get('r',0)): print(k,len(v),'exp',round(v[0]['exp']),'r',v[0].get('r'),'d',v[0].get('d'))
