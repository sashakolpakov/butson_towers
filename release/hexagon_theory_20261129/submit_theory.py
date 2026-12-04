"""Deposit the audited theory article and its finite replay bundle on Hexagon."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
from io import BytesIO
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import sys
from urllib.error import HTTPError
from urllib.request import Request, build_opener
import uuid

ROOT = Path('/Users/sasha/butson_towers')
RELEASE = ROOT/'release/hexagon_theory_20261129'
PRIVATE = ROOT/'.local/hexagon-theory-20261129'
ORIGIN = 'https://hexagonmath.org'
TITLE = 'New Hadamard orders via multiplicative functions'

spec = importlib.util.spec_from_file_location(
    'hexagon_credentials', ROOT/'release/hexagon_2611_01070_v2/upload_version.py')
old = importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)

def require(condition, message):
    if not condition:
        raise ValueError(message)

def sha(raw):
    return hashlib.sha256(raw).hexdigest()

def private_json(path, value):
    old.private_json(path, value)

def save(state):
    private_json(PRIVATE/'state.json', state)

def state_read():
    path = PRIVATE/'state.json'
    return json.loads(path.read_text()) if path.exists() else None

def local_release():
    manifest = json.loads((RELEASE/'submission-manifest.json').read_text())
    metadata_raw = (RELEASE/'metadata.json').read_bytes()
    require(manifest['title'] == TITLE, 'Wrong article title')
    require(sha(metadata_raw) == manifest['metadata_sha256'], 'Metadata changed')
    require(sha((RELEASE/'source.zip').read_bytes()) == manifest['source_archive_sha256'], 'Source archive changed')
    require(sha((ROOT/'theory/manuscript/main.tex').read_bytes()) == manifest['source_sha256'], 'Working manuscript changed')
    checks = json.loads((RELEASE/'validation.json').read_text())
    require(checks['all_local_checks_passed'] is True, 'Local checks incomplete')
    require(checks['fresh_extracted_replay_tests_passed'] == 69, 'Extracted replay tests missing')
    require(checks['fresh_extracted_cli_replays_passed'] == 4, 'Extracted CLI replays missing')
    return manifest, json.loads(metadata_raw)

class Session:
    def __init__(self):
        self.token = old.credential()
        self.opener = build_opener(old.NoRedirect())
        PRIVATE.mkdir(parents=True, exist_ok=True, mode=0o700)
        os.chmod(PRIVATE, 0o700)

    def request(self, method, path, body=None, raw=None, binary=False, idempotency_key=None):
        require(path.startswith('/api/v1/submissions'), 'Only the official deposit API is allowed')
        require('://' not in path and '\n' not in path and '\r' not in path, 'Invalid API path')
        require(body is None or raw is None, 'Ambiguous body')
        data = json.dumps(body).encode() if body is not None else raw
        if method == 'POST' and data is None:
            data = b''
        headers = {'User-Agent': 'Mozilla/5.0', 'Accept': 'application/json',
                   'Authorization': 'Bearer '+self.token}
        if data is not None:
            headers['Content-Type'] = 'application/octet-stream' if raw is not None else 'application/json'
        if idempotency_key:
            headers['Idempotency-Key'] = idempotency_key
        request = Request(ORIGIN+path, data=data, headers=headers, method=method)
        try:
            with self.opener.open(request, timeout=55) as response:
                content = response.read()
                value = content if binary else (json.loads(content) if content else {})
                status = response.status
        except HTTPError as error:
            private_json(PRIVATE/'last-error.json', {'method':method, 'path':path,
                'status':error.code, 'body':error.read().decode(errors='replace')})
            raise ValueError(f'Hexagon returned HTTP{error.code}; response saved privately') from None
        if binary:
            return value
        number = len(list(PRIVATE.glob('response-*.json')))+1
        private_json(PRIVATE/f'response-{number:03d}.json',
            {'method':method,'path':path,'status':status,'body':value})
        return value

def check_state(manifest, state):
    require(state['source_archive_sha256'] == manifest['source_archive_sha256']
            and state['metadata_sha256'] == manifest['metadata_sha256'],
            'Existing draft belongs to different source or metadata bytes')

def stage(session):
    manifest, metadata = local_release()
    state = state_read()
    if state is None:
        state = {'source_archive_sha256':manifest['source_archive_sha256'],
                 'metadata_sha256':manifest['metadata_sha256'],
                 'idempotency_key':'theory-20261129-'+str(uuid.uuid4()),
                 'committed':False}
        save(state)
    check_state(manifest, state)
    require(not state['committed'], 'Already committed; use status')
    if 'draft_id' not in state:
        response = session.request('POST','/api/v1/submissions',body=metadata,
                                   idempotency_key=state['idempotency_key'])
        draft_id = response.get('draftId') or response.get('id') or (response.get('draft') or {}).get('id')
        require(isinstance(draft_id,str) and re.fullmatch(r'[A-Za-z0-9_-]{1,128}',draft_id),
                'Create response has no valid draft ID')
        state['draft_id'] = draft_id
        save(state)
    base = '/api/v1/submissions/'+state['draft_id']
    draft = session.request('GET',base)
    require(draft['status'] == 'uploading' and not draft.get('receipt'), 'Draft is not editable')
    if not state.get('upload_id'):
        upload = session.request('POST',base+'/uploads',body={
            'kind':'source-archive','filename':'source.zip','relativePath':'source.zip',
            'contentType':'application/zip','sizeBytes':(RELEASE/'source.zip').stat().st_size})
        state.update(upload_id=upload['uploadId'],part_size=upload['partSizeBytes'])
        save(state)
    upload_base = base+'/uploads/'+state['upload_id']
    if not state.get('upload_complete'):
        raw = (RELEASE/'source.zip').read_bytes()
        for part,offset in enumerate(range(0,len(raw),state['part_size']),1):
            session.request('PUT',upload_base+'/parts/'+str(part),raw=raw[offset:offset+state['part_size']])
        session.request('POST',upload_base+'/complete')
        state['upload_complete'] = True
        save(state)
    expansion = session.request('POST',upload_base+'/expand')
    expected = {row['path']:row for row in manifest['source_archive_members']}
    require(len(expansion['files']) == len(expected), 'Expanded file count differs')
    for row in expansion['files']:
        require(row['path'] in expected, 'Unexpected expanded file')
        local = expected[row['path']]
        require(row['sha256'] == local['sha256'] and row['sizeBytes'] == local['bytes'],
                'Expanded source or replay file differs')
    state['remote_expanded_files_verified'] = len(expected)
    save(state)
    session.request('POST',upload_base+'/entry-point',body={'relativePath':'main.tex'})
    precheck = session.request('GET',base+'/preview/check')
    require(precheck.get('ready') is True and not precheck.get('truncated'), 'Static source check not ready')
    previous = session.request('GET',base+'/preview')
    current = previous.get('preview') or {}
    if current.get('digest') != precheck['digest'] or current.get('status') not in ('queued','running','succeeded'):
        previous = session.request('POST',base+'/preview')
    state['preview_digest'] = previous['digest']
    save(state)
    print(json.dumps({'staged':True,'title':TITLE,
        'expanded_files_verified':len(expected),'preview_status':(previous.get('preview') or {}).get('status')}))

def preview(session):
    manifest,_ = local_release()
    state = state_read()
    require(state is not None, 'No staged submission')
    check_state(manifest,state)
    value = session.request('GET','/api/v1/submissions/'+state['draft_id']+'/preview')
    result = value.get('preview') or {}
    print(json.dumps({'preview_status':result.get('status'),'current':result.get('current'),
        'gate':(value.get('gate') or {}).get('state')}))

def status(session):
    state = state_read()
    require(state is not None and state.get('draft_id'), 'No retained draft')
    draft = session.request('GET','/api/v1/submissions/'+state['draft_id'])
    receipt = draft.get('receipt') or state.get('receipt') or {}
    public = {'title':TITLE,'identifier':receipt.get('identifier') or draft.get('workIdentifier'),
        'version_id':receipt.get('versionId') or draft.get('versionId'),
        'status':draft.get('status'),'received_at':receipt.get('receivedAt'),
        'checked_at_utc':datetime.now(timezone.utc).isoformat(),
        'committed':state.get('committed',False),
        'server_preview_verified':state.get('server_preview_verified',False),
        'server_preview_pages':state.get('server_preview_pages'),
        'expanded_files_verified':state.get('remote_expanded_files_verified'),
        'source_tree_sha256':receipt.get('sourceTreeSha256'),
        'jobs':[{'kind':job.get('kind'),'status':job.get('status')} for job in draft.get('jobs',[])]}
    (RELEASE/'submission-status.json').write_text(json.dumps(public,indent=2)+'\n')
    print(json.dumps(public))

def commit(session):
    from pypdf import PdfReader
    manifest,metadata = local_release()
    state = state_read()
    require(state is not None, 'No staged submission')
    check_state(manifest,state)
    if state.get('committed'):
        return status(session)
    require(state.get('remote_expanded_files_verified') == len(manifest['source_archive_members']),
            'Expanded-source verification missing')
    base = '/api/v1/submissions/'+state['draft_id']
    draft = session.request('GET',base)
    if draft.get('receipt'):
        require(state.get('server_preview_verified'), 'No verified preview before retained receipt')
        require(draft['receipt'].get('title') == TITLE, 'Wrong receipt title')
        state.update(committed=True,receipt=draft['receipt'])
        save(state)
        return status(session)
    require(draft['status'] == 'uploading', 'Submission is no longer editable')
    remote = draft['metadataJson']
    remote = json.loads(remote) if isinstance(remote,str) else remote
    for key in metadata.keys()-{'authors'}:
        require(remote.get(key) == metadata[key], 'Remote metadata differs: '+key)
    expected_authors = metadata['authors']
    observed = remote.get('authors')
    if observed != expected_authors:
        projected = [{**author,'orcid':None} for author in expected_authors]
        require(observed == projected, 'Remote author identity differs')
        (RELEASE/'author-service-projection.json').write_text(json.dumps({
            'requested_authors':expected_authors,'returned_authors':observed,
            'standing_preferences_unchanged':True,
            'explanation':'The service projects the submitted ORCID to null, as observed on the companion article. The ORCID is present in the submitted metadata.'},indent=2)+'\n')
    value = session.request('GET',base+'/preview')
    result = value.get('preview') or {}
    require(result.get('status') == 'succeeded' and result.get('current') is True
        and result.get('hasPdf') is True and (value.get('gate') or {}).get('allowed') is True,
        'A successful current server preview is required')
    require(result.get('digest') == value.get('digest') == state['preview_digest'], 'Preview digest changed')
    raw = session.request('GET',base+'/preview/pdf',binary=True)
    server = PdfReader(BytesIO(raw))
    local = PdfReader(RELEASE/'manuscript.pdf')
    require(len(server.pages) == len(local.pages) == manifest['pages'], 'Server preview pagination differs')
    normalize = lambda value:re.sub(r'[^a-z0-9]','',value.lower())
    server_text = normalize('\n'.join(p.extract_text() for p in server.pages))
    local_text = normalize('\n'.join(p.extract_text() for p in local.pages))
    require(normalize(TITLE) in normalize(server.pages[0].extract_text()), 'Server preview title differs')
    require(server_text == local_text, 'Server preview text differs from the audited local PDF')
    descriptor = os.open(PRIVATE/'preview.pdf',os.O_WRONLY|os.O_CREAT|os.O_TRUNC,0o600)
    with os.fdopen(descriptor,'wb') as stream:
        stream.write(raw)
    state.update(server_preview_verified=True,server_preview_pages=len(server.pages),
                 server_preview_sha256=sha(raw),full_preview_text_matches_local=True)
    save(state)
    response = session.request('POST',base+'/commit')
    receipt = response.get('receipt') or {}
    require(receipt.get('title') == TITLE and re.fullmatch(r'\d{4}\.\d{5}',receipt.get('identifier','')),
            'Commit receipt does not identify the requested article')
    require(receipt.get('versionId') == receipt['identifier']+'v1','Unexpected initial version')
    state.update(committed=True,receipt=receipt)
    save(state)
    private_json(PRIVATE/'receipt.local',response)
    status(session)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('phase',choices=('stage','preview','commit','status'))
    args = parser.parse_args()
    try:
        {'stage':stage,'preview':preview,'commit':commit,'status':status}[args.phase](Session())
    except (ValueError,OSError,KeyError,TypeError) as error:
        print(str(error),file=sys.stderr)
        raise SystemExit(1)
