from concurrent.futures import ThreadPoolExecutor
from urllib.request import Request,urlopen
from urllib.error import HTTPError
from pathlib import Path
import datetime,json,hashlib
root=Path(__file__).resolve().parent
repos=['new-hadamard-orders-above-10000','hadamard-orders-7516-14556-16012','hadamard-order-15896','hadamard-order-4792','hadamard-orders-5164-and-8332']
jobs=[]
for name in repos:
 for f in ['README.md','paper/main.tex','ADMISSION.md','CITATION.cff']:
  jobs.append((name+'/'+f,'https://raw.githubusercontent.com/jeff-kline/'+name+'/main/'+f))
 for suffix in ['', '/releases','/commits?path=paper/main.tex&per_page=100']:
  key={'':'repository.json','/releases':'releases.json','/commits?path=paper/main.tex&per_page=100':'paper-commits.json'}[suffix]
  jobs.append((name+'/'+key,'https://api.github.com/repos/jeff-kline/'+name+suffix))
jobs.extend([('hadamard-order-15896/orders-below-10000.tsv','https://raw.githubusercontent.com/jeff-kline/hadamard-order-15896/main/audit/orders-below-10000.tsv'),('new-hadamard-orders-above-10000/tree.json','https://api.github.com/repos/jeff-kline/new-hadamard-orders-above-10000/git/trees/main?recursive=1')])
def get(job):
 name,url=job;p=root/name;p.parent.mkdir(parents=True,exist_ok=True)
 try:
  with urlopen(Request(url,headers={'User-Agent':'primary-Hadamard-order-priority-audit/1'}),timeout=25) as r:
   b=r.read();p.write_bytes(b);return {'path':str(p),'url':url,'redirected_url':r.url,'http_status':r.status,'byte_count':len(b),'sha256':hashlib.sha256(b).hexdigest()}
 except Exception as e:return {'url':url,'error':str(e)}
records=list(ThreadPoolExecutor(10).map(get,jobs))
(root/'primary-fetch-manifest.json').write_text(json.dumps({'retrieved_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'sources':records},indent=2)+'\n')
print('retrieved',len(records),'errors',[r for r in records if 'error'in r])
for name in repos:
 d=json.loads((root/name/'repository.json').read_text()); rel=json.loads((root/name/'releases.json').read_text()); cs=json.loads((root/name/'paper-commits.json').read_text())
 print(name,'created',d.get('created_at'),'pushed',d.get('pushed_at'),'latestPaper',cs[0]['sha'] if cs else None)
 print('releases',[(x['tag_name'],x['published_at'],x['created_at']) for x in rel])
 print('earliestPaper',cs[-1]['sha'],cs[-1]['commit']['author']['date'],cs[-1]['commit']['committer']['date'])
