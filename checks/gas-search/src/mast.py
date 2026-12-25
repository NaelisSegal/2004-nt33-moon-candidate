import requests,json,sys
def q(p):
    r={'service':'Mast.Caom.Filtered','format':'json','pagesize':5000,'params':{'columns':'target_name,obs_id,t_exptime,dataRights,filters,calib_level,t_min','filters':[{'paramName':'obs_collection','values':['JWST']},{'paramName':'proposal_id','values':[p]},{'paramName':'instrument_name','values':['NIRSPEC/IFU']}]}}
    return requests.post('https://mast.stsci.edu/api/v0/invoke',data={'request':json.dumps(r)},timeout=100).json()['data']
R=[d for p in sys.argv[1:] for d in q(p)]
json.dump(R,open('results/mast_ctl.json','w'))
for d in sorted(R,key=lambda d:(d['obs_id'])):
    if d['calib_level']==2 and 'nrs1' in d['obs_id']: print(d['target_name'],d['obs_id'],d['filters'],round(d['t_exptime']),d['dataRights'],round(d['t_min'],2))
