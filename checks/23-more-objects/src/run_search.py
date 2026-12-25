"""Runs the repo's search/v2run.py unchanged on Windows: worker processes (fork) are replaced by threads. The maths is untouched.
usage: run_search.py workdir   (workdir holds manifest.json; data is read from moons-23/data)"""
import sys,os,runpy,multiprocessing as mp,concurrent.futures as cf
class Threads(cf.ThreadPoolExecutor):
    def __init__(s,n=None,mp_context=None,**k): super().__init__(n)
cf.ProcessPoolExecutor=Threads; mp.get_context=lambda *a:None
B=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(sys.argv[1]); os.environ['NOINJ']='1'; os.environ['OPENBLAS_NUM_THREADS']='1'; os.makedirs('cache',exist_ok=True); os.makedirs('out',exist_ok=True)
sys.path.insert(0,B+'/repo/search'); sys.argv=['v2run.py']; runpy.run_path(B+'/repo/search/v2run.py',run_name='__main__')
