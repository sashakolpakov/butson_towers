"""Update existing Hexagon article 2611.01070 with an audited main.tex only."""
from pathlib import Path
from io import BytesIO
import argparse,datetime,hashlib,importlib.util,json,os,re,sys

ROOT=Path('/Users/sasha/butson_towers')
RELEASE=ROOT/'release/hexagon_2611_01070_v4'
PRIVATE=ROOT/'.local/hexagon-2611-01070-v4'
IDENTIFIER='2611.01070';PARENT=IDENTIFIER+'v3';VERSION=IDENTIFIER+'v4'
spec=importlib.util.spec_from_file_location('hexagon_prior_safe_client',ROOT/'release/hexagon_2611_01070_v2/upload_version.py')
api=importlib.util.module_from_spec(spec);spec.loader.exec_module(api);api.PRIVATE=PRIVATE
require=api.require
def sha(data):return hashlib.sha256(data).hexdigest()
def save(value):api.private_json(PRIVATE/'state.json',value)
def load():return json.loads((PRIVATE/'state.json').read_text())if(PRIVATE/'state.json').exists()else None
def read_release():
 m=json.loads((RELEASE/'submission-manifest.json').read_text())
 b=(RELEASE/'metadata.json').read_bytes();meta=json.loads(b)
 require(m['identifier']==IDENTIFIER and m['expected_version']==VERSION,'Wrong release target')
 require(sha((RELEASE/'main.tex').read_bytes())==m['source_sha256'] and sha(b)==m['metadata_sha256'],'Release bytes changed')
 require(sha((ROOT/'manuscript/hadamard_7572_announcement.tex').read_bytes())==m['source_sha256'],'Working manuscript differs from audited release')
 checks=json.loads((RELEASE/'validation.json').read_text())
 require(checks['all_local_checks_passed'] and checks['source_sha256']==m['source_sha256'],'Local release verification incomplete')
 code=json.loads((RELEASE/'code-snapshot-public.json').read_text())
 require(code['published'] and code['tag']=='hexagon-2611.01070-v4-code' and code['public_source_matches'],'Public reproduction snapshot not verified')
 return m,meta
def state_for(m):
 s=load()
 if s:require(s['source_sha256']==m['source_sha256'] and s['metadata_sha256']==m['metadata_sha256'],'Retained draft belongs to different release bytes')
 return s
def verify_draft(value,editable=False):
 require(value.get('workIdentifier')==IDENTIFIER,'Wrong article')
 if editable:require(value.get('status')=='uploading' and not value.get('receipt'),'Draft is not editable')
 require(value.get('versionId')in(None,PARENT,VERSION),'Unexpected revision version')
def stage(session):
 m,meta=read_release();s=state_for(m)
 old=json.loads((ROOT/'.local/hexagon-2611-01070-manuscript/state.json').read_text())
 require(old['identifier']==IDENTIFIER and old['version_id']==PARENT and old['committed'],'Wrong published parent receipt')
 parent=session.request('GET','/api/v1/submissions/'+old['draft_id'])
 require(parent['status']=='published' and parent['versionId']==PARENT,'Expected published version3')
 if s is None:
  latest=session.request('GET','/api/v1/works/'+IDENTIFIER)['work']
  require(latest['identifier']==IDENTIFIER and latest['versionId']==PARENT and latest['status']=='published','Public latest version changed')
  response=session.request('POST','/api/v1/submissions/'+old['draft_id']+'/revise')
  draft_id=response.get('draftId')or response.get('id')or(response.get('draft')or{}).get('id')
  require(isinstance(draft_id,str)and re.fullmatch(r'[A-Za-z0-9_-]{1,128}',draft_id)and draft_id!=old['draft_id'],'Revision did not return a distinct draft')
  s=dict(identifier=IDENTIFIER,parent_version=PARENT,expected_version=VERSION,draft_id=draft_id,
     source_sha256=m['source_sha256'],metadata_sha256=m['metadata_sha256'],committed=False,
     created_by_existing_article_revise_route=True)
  save(s)
 require(not s['committed'],'Already committed; inspect status')
 base='/api/v1/submissions/'+s['draft_id'];draft=session.request('GET',base);verify_draft(draft,True)
 if not s.get('inherited_files_removed'):
  prior={(x['relativePath'],x['kind'],x['sizeBytes'])for x in parent['uploads']}
  require(all((x['relativePath'],x['kind'],x['sizeBytes'])in prior for x in draft['uploads']),
          'Existing draft contains changes beyond unchanged parent copies; preserve them for review')
  for upload in draft['uploads']:session.request('DELETE',base+'/uploads/'+upload['id'])
  require(not session.request('GET',base)['uploads'],'Inherited copies remain')
  s['inherited_files_removed']=True;save(s)
 session.request('PATCH',base,body=meta)
 if not s.get('upload_id'):
  result=session.request('POST',base+'/uploads',body=dict(kind='source',filename='main.tex',relativePath='main.tex',contentType='application/x-tex',sizeBytes=m['source_bytes']))
  s.update(upload_id=result['uploadId'],part_size=result['partSizeBytes']);save(s)
 if not s.get('upload_complete'):
  data=(RELEASE/'main.tex').read_bytes();upload_base=base+'/uploads/'+s['upload_id']
  for n,offset in enumerate(range(0,len(data),s['part_size']),1):session.request('PUT',upload_base+'/parts/'+str(n),raw=data[offset:offset+s['part_size']])
  session.request('POST',upload_base+'/complete');s['upload_complete']=True;save(s)
 draft=session.request('GET',base)
 require(len(draft['uploads'])==1 and draft['uploads'][0]['relativePath']=='main.tex' and draft['uploads'][0]['kind']=='source'and draft['uploads'][0]['sizeBytes']==m['source_bytes'],'Unexpected remote upload tree')
 static=session.request('GET',base+'/preview/check')
 require(static.get('ready')is True and not static.get('truncated'),'Static source check is not ready')
 s['preview_digest']=static['digest'];save(s)
 existing=session.request('GET',base+'/preview')
 preview=existing.get('preview')or{}
 if not(preview.get('digest')==s['preview_digest']and preview.get('status')in('queued','running','succeeded')):
  existing=session.request('POST',base+'/preview')
 s['preview_requested']=True;save(s)
 print(json.dumps(dict(staged=True,identifier=IDENTIFIER,expected_version=VERSION,uploaded_files=['main.tex'],preview_status=(existing.get('preview')or{}).get('status'))))
def preview(session):
 m,_=read_release();s=state_for(m);require(s is not None,'No staged revision')
 value=session.request('GET','/api/v1/submissions/'+s['draft_id']+'/preview')
 result=value.get('preview')or{}
 print(json.dumps(dict(identifier=IDENTIFIER,expected_version=VERSION,preview_status=result.get('status'),current=result.get('current'),gate=(value.get('gate')or{}).get('state'))))
 return value
def receipt_ok(value):
 r=value.get('receipt')or{}
 require(r.get('identifier')==IDENTIFIER and r.get('versionId')==VERSION and r.get('title')=='Butson towers and high-rank Hadamard matrices','Receipt is not version4 of the requested article')
 return r
def commit(session):
 from pypdf import PdfReader
 m,meta=read_release();s=state_for(m);require(s is not None,'No staged revision')
 if s['committed']:return status(session)
 base='/api/v1/submissions/'+s['draft_id'];draft=session.request('GET',base)
 if draft.get('receipt')and draft.get('versionId')==VERSION:
  require(s.get('server_preview_verified'),'No verified preview precedes retained commit')
  s.update(committed=True,version_id=VERSION,receipt=receipt_ok(draft));save(s);return status(session)
 verify_draft(draft,True)
 remote=draft['metadataJson'];remote=json.loads(remote)if isinstance(remote,str)else remote
 for key in meta.keys()-{'authors'}:
  require(remote.get(key)==meta.get(key),'Remote metadata mismatch: '+key)
 if remote.get('authors')!=meta['authors']:
  # The service already projects the unclaimed v3 author's ORCID to null.
  # Retain the requested ORCID in the payload, and permit only that same
  # existing public-author projection. Any identity or affiliation change fails.
  public=session.request('GET','/api/v1/works/'+IDENTIFIER)['work']
  require(public.get('versionId')==PARENT and public.get('status')=='published','Published parent changed during final metadata verification')
  prior=public['authors']
  expected=[dict(name=a['name'],affiliation=a.get('affiliation'),orcid=None)for a in meta['authors']]
  previous=[{k:a.get(k)for k in ('name','affiliation','orcid')}for a in prior]
  require(remote.get('authors')==expected==previous,'Remote author identity differs from the existing published article')
  projection=dict(requested_authors=meta['authors'],returned_authors=remote['authors'],
    identical_to_previous_public_author_projection=True,standing_preferences_unchanged=True,
    explanation='Hexagon returns a null ORCID for this unclaimed author, as in published v3; the requested ORCID remains in the submitted metadata payload.')
  (RELEASE/'author-service-projection.json').write_text(json.dumps(projection,indent=2)+'\n')
 require(len(draft['uploads'])==1 and draft['uploads'][0]['relativePath']=='main.tex' and draft['uploads'][0]['sizeBytes']==m['source_bytes'],'Unexpected upload tree before commit')
 value=session.request('GET',base+'/preview');result=value.get('preview')or{}
 require(result.get('status')=='succeeded'and result.get('current')is True and result.get('hasPdf')is True and(value.get('gate')or{}).get('allowed')is True,'Successful current preview required')
 require(result.get('digest')==value.get('digest')==s['preview_digest'],'Preview no longer matches uploaded source tree')
 data=session.request('GET',base+'/preview/pdf',binary=True);pdf=PdfReader(BytesIO(data))
 require(len(pdf.pages)==m['pages'],'Server preview pagination differs')
 normalize=lambda t:re.sub('[^a-z0-9]','',t.lower())
 first=normalize(pdf.pages[0].extract_text());text=normalize('\n'.join(p.extract_text()for p in pdf.pages))
 require('fortynine'in first and 'seventeen'in first,'Server preview abstract counts differ')
 orders=json.loads((ROOT/'certificates/scalar-lift/completed-order-inventory-v3.json').read_text())['completed_new_real_orders']
 require(all(str(n)in text for n in orders),'A new order is absent from the server preview')
 require(all(x in text for x in ('246090','442962','runningtheverificationprograms','hexagon261101070v4code')),'Server preview lacks comparison or reproduction instructions')
 (PRIVATE/'preview.pdf').write_bytes(data);os.chmod(PRIVATE/'preview.pdf',0o600)
 s.update(server_preview_verified=True,server_preview_pages=len(pdf.pages),server_preview_sha256=sha(data));save(s)
 result=session.request('POST',base+'/commit');r=receipt_ok(result)
 s.update(committed=True,version_id=VERSION,receipt=r);save(s)
 api.private_json(PRIVATE/'receipt.local',result)
 return status(session)
def status(session):
 m,_=read_release();s=state_for(m);require(s is not None,'No revision state')
 draft=session.request('GET','/api/v1/submissions/'+s['draft_id']);verify_draft(draft)
 if s['committed']:
  r=receipt_ok(draft)
  public=dict(schema='hexagon-manuscript-only-revision-v2',identifier=IDENTIFIER,previous_version=PARENT,
    version_id=VERSION,title=r['title'],status=draft['status'],received_at=r['receivedAt'],
    checked_at_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),operation='revision_of_existing_published_article',
    new_article_created=False,uploaded_files=[dict(path='main.tex',sha256=m['source_sha256'],bytes=m['source_bytes'])],
    remote_file_count=1,ancillary_files=0,source_archive_uploaded=False,repository_cited_in_references=True,
    server_preview='succeeded',server_preview_pages=s['server_preview_pages'],local_pdf_pages=m['pages'],
    source_tree_sha256=r.get('sourceTreeSha256'),private_receipt_saved_in_ignored_local_directory=True,
    jobs=[dict(kind=x.get('kind'),status=x.get('status'))for x in draft.get('jobs',[])])
  (RELEASE/'submission-status.json').write_text(json.dumps(public,indent=2)+'\n')
 print(json.dumps(dict(identifier=IDENTIFIER,version=VERSION,status=draft['status'],committed=s['committed'],
     jobs=[dict(kind=x.get('kind'),status=x.get('status'))for x in draft.get('jobs',[])])))
def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('phase',choices=('stage','preview','commit','status'));args=parser.parse_args()
 {'stage':stage,'preview':preview,'commit':commit,'status':status}[args.phase](api.Session())
if __name__=='__main__':
 try:main()
 except (ValueError,OSError,KeyError,TypeError)as e:
  print(str(e),file=sys.stderr);raise SystemExit(1)
