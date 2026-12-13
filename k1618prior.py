from concurrent.futures import ThreadPoolExecutor
import json, requests
from kcatalog import D
from lightcurves import search,get
d=D/'9412623'
def zen():
    r=requests.get('https://zenodo.org/api/records',params={'q':'"Kepler-1618" OR "KOI-4640" OR "K04640" OR "9412623" OR "271546110" OR "2080067440445173760"','size':25},timeout=40)
    print('zenodo',r.status_code,flush=True)
    if r.ok:
        (d/'zenodo.json').write_bytes(r.content)
        print([a['metadata']['title'][:95] for a in r.json()['hits']['hits']],flush=True)
def oa():
    r=requests.get('https://api.openalex.org/works',params={'search':'"Kepler-1618" OR "KIC 9412623" OR "KOI-4640"','select':'title,doi,publication_year','per_page':50},timeout=40)
    print('Openalex',r.status_code,flush=True)
    if r.ok:
        (d/'openalex.json').write_bytes(r.content)
        print([a['title'][:85] for a in r.json()['results']],flush=True)
def t():
    files=search([271546110])
    print('spoc',len(files),flush=True)
    (d/'tess.txt').write_text('\n'.join(files))
    for f in files:get(f)
if __name__=='__main__':
    with ThreadPoolExecutor(3) as pool:
        jobs=[pool.submit(job) for job in [t,zen,oa]]
        for job in jobs:job.result()
