"""Separate, resumable openFDA label audit. Never edits the original analysis."""
from pathlib import Path
from datetime import datetime, timezone
import json, hashlib, subprocess, time, os
import pandas as pd

FIELDS = ['safetyreportid','safetyreportversion','receiptdate','serious','seriousnessother']
def digest(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return h.hexdigest()
def load_cohort(root):
    root=Path(root)
    demo=root/'data/intermediate/FAERS_DEMO_ALL.csv'
    flags=root/'data/intermediate/FAERS_OUTCOME_FLAGS.csv'
    d=pd.read_csv(demo,usecols=['PRIMARYID','CASEID','CASEVERSION','FDA_DT','QUARTER'],dtype=str)
    f=pd.read_csv(flags,dtype=str).rename(columns={'SERIOUS':'legacy_flag'})
    assert d.PRIMARYID.is_unique and d.CASEID.is_unique and f.PRIMARYID.is_unique
    assert set(f.PRIMARYID)<=set(d.PRIMARYID)
    d=d.merge(f,on='PRIMARYID',how='left',validate='one_to_one')
    d['group']=d.legacy_flag.map({'1':'selected_six','0':'OT_only'}).fillna('no_OUTC')
    return d, {str(p):digest(p) for p in [demo,flags]}
def choose(d, mode='sample', per_stratum=100):
    if mode=='full':return d.sort_values('CASEID').reset_index(drop=True)
    if mode!='sample':raise ValueError('mode must be sample or full')
    return d.groupby(['group','QUARTER'],group_keys=False).sample(n=per_stratum,random_state=42).sort_values('CASEID').reset_index(drop=True)
def batch_id(ids):return hashlib.sha256('\n'.join(sorted(ids)).encode()).hexdigest()
def fetch(target, work, max_requests=30, batch_size=50):
    """Budget includes retries. Cache persists between runs. No API key is needed for a bounded run.
    The public daily quota is shared per IP; a local budget cannot know other applications' usage.
    Full mode is resumable across runs/days. HTTP 429 stops immediately.
    """
    work=Path(work);cache=work/'cache';cache.mkdir(parents=True,exist_ok=True)
    used=0;completed=0
    already_queried=set()
    for cached in cache.glob('*.json'):
        already_queried.update(json.loads(cached.read_text())['requested_ids'])
    ids=[cid for cid in target.CASEID.astype(str).tolist() if cid not in already_queried]
    for start in range(0,len(ids),batch_size):
        batch=ids[start:start+batch_size];dest=cache/(batch_id(batch)+'.json')
        if dest.exists():continue
        if used>=max_requests:break
        search='safetyreportid:('+' OR '.join(batch)+')'
        error=None
        for attempt in range(3):
            if used>=max_requests:break
            used+=1
            cmd=['curl','--silent','--show-error','--max-time','90','--get','https://api.fda.gov/drug/event.json','--data-urlencode','search='+search,'--data-urlencode','limit='+str(len(batch)),'--write-out','\n%{http_code}']
            r=subprocess.run(cmd,capture_output=True)
            if r.returncode:
                error='curl transport failure code '+str(r.returncode)
            else:
                body,_,status=r.stdout.rpartition(b'\n')
                if status==b'429':raise RuntimeError('FDA rate limit reached. Resume later; do not discard cache.')
                try:payload=json.loads(body)
                except ValueError:payload={}
                if status in [b'200',b'404']:
                    if status==b'404' and payload.get('error',{}).get('code')!='NOT_FOUND':raise RuntimeError('Unexpected 404 response')
                    results=payload.get('results',[])
                    total=payload.get('meta',{}).get('results',{}).get('total',0)
                    if total>len(results):raise RuntimeError('Truncated API response; reduce batch size and inspect duplicates')
                    records=[{k:x.get(k) for k in FIELDS} for x in results]
                    if any(str(x['safetyreportid']) not in batch for x in records):raise RuntimeError('Unexpected case ID')
                    frozen={'retrieved_utc':datetime.now(timezone.utc).isoformat(),'requested_ids':batch,'query_without_credentials':search,'response_sha256':hashlib.sha256(body).hexdigest(),'http_status':int(status),'source_last_updated':payload.get('meta',{}).get('last_updated'),'records':records}
                    temp=dest.with_suffix('.partial');temp.write_text(json.dumps(frozen,indent=2));temp.replace(dest)
                    completed+=1;error=None;break
                error='FDA HTTP '+status.decode(errors='replace')
                if status not in [b'500',b'502',b'503',b'504']:raise RuntimeError(error)
            if attempt<2:time.sleep(2**attempt)
        if error:raise RuntimeError(error)
        print(f'Cached {completed} new batches; {used}/{max_requests} requests',flush=True)
        time.sleep(0.3)
    return {'requests_used':used,'new_batches':completed}
def classify(local, candidates, queried):
    if not queried:return 'not_queried',None
    if not candidates:return 'not_found',None
    same=[x for x in candidates if str(x.get('safetyreportversion'))==str(local['CASEVERSION']) and str(x.get('receiptdate'))==str(local['FDA_DT'])]
    if not same:return 'version_or_date_mismatch',None
    if len(same)!=1:return 'ambiguous_match',None
    r=same[0];value=r.get('serious')
    if value=='1':return 'matched_serious',1
    if value=='2':return 'matched_nonserious',0
    return 'matched_missing_or_invalid',None

def summarize(target,work,source_hashes):
    work=Path(work);queried=set();records={};snapshots=set()
    for f in sorted((work/'cache').glob('*.json')):
        c=json.loads(f.read_text());queried.update(c['requested_ids']);snapshots.add(c.get('source_last_updated'))
        for r in c['records']:
            cid=str(r['safetyreportid']);old=records.setdefault(cid,[])
            if r not in old:old.append(r)
    rows=[]
    for row in target.to_dict('records'):
        status,label=classify(row,records.get(row['CASEID'],[]),row['CASEID'] in queried)
        rows.append({**row,'match_status':status,'candidate_serious_label':label})
    out=pd.DataFrame(rows);out['candidate_serious_label']=out.candidate_serious_label.astype('Int64')
    counts=pd.crosstab(out['group'],out.match_status)
    run=work/'reports'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ');run.mkdir(parents=True)
    out.to_csv(run/'label_comparison.csv',index=False);counts.to_csv(run/'coverage_by_group.csv')
    eligible=out.candidate_serious_label.notna()
    meta={'target_reports':len(out),'queried_reports':int(out.match_status.ne('not_queried').sum()),'strictly_labeled':int(eligible.sum()),'unresolved':int((~eligible).sum()),'source_update_dates':sorted(str(x) for x in snapshots),'input_sha256':source_hashes,'label_policy':'Exact CASEID, CASEVERSION and FDA_DT; missing/mismatch excluded from candidate labels. These are audit candidates, not an approved analysis cohort.'}
    (run/'provenance.json').write_text(json.dumps(meta,indent=2))
    print(counts.to_string());print(json.dumps(meta,indent=2));print('New audit report:',run)
    return out,counts,meta,run
