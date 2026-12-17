"""Build a private, standalone pLannotate nucleotide index from source references."""
from __future__ import annotations

import csv
from datetime import datetime, timezone
import hashlib
import json
import re
from pathlib import Path
import shutil
import sqlite3
import subprocess

from Bio.Seq import Seq

from . import engine,library
from .sequence_io import read_bytes,from_dict

SELECTION_POLICY='eligible-source-semantics-without-unresolved-conflicts-v2'
PROFILES={'source':SELECTION_POLICY,'parts':'eligible-parts-without-context-roles-or-unresolved-conflicts-v1'}
CONTEXT_ROLES=frozenset(('generic','region','engineered_region'))
SEARCH_TYPE_POLICY='explicit-regulatory-role-v1'
REGULATORY_TYPES={'promoter':'promoter','terminator':'terminator','rbs':'RBS','operator':'operator','polya':'polyA_signal'}
PART_IDENTITY_POLICY='canonical-sequence-sha256-v1'
METADATA_POLICY=library.REFERENCE_METADATA_POLICY


def _metadata_fields(c):
    f=c.features[0];q=f.qualifiers
    return dict(name=f.label,type=f.type,role=f.role,aliases=q['library_aliases'],
                source_urls=q['library_source_urls'],licenses=q['library_licenses'],
                role_resolution=q.get('library_role_choice',['legacy-consensus'])[0],
                role_alternatives=q.get('library_role_alts',[f.role]),type_alternatives=q.get('library_type_alts',[f.type]))


def _reference_options(manifest):
    if 'reference_selection' not in manifest:return {}
    value=manifest['reference_selection']
    keys={'policy','excluded_sequence_sha256','excluded_records','excluded_observations'}
    if (manifest['schema_version']!=5 or not isinstance(value,dict) or set(value)!=keys or
        value['policy']!=library.SELECTION_POLICY):
        raise ValueError('Unsupported index reference exclusion policy.')
    hashes=value['excluded_sequence_sha256']
    if (not isinstance(hashes,list) or not hashes or
        any(not isinstance(x,str) or not re.fullmatch('[0-9a-f]{64}',x) for x in hashes) or
        hashes!=sorted(set(hashes)) or
        any(type(value[k]) is not int or value[k]<0 for k in ('excluded_records','excluded_observations')) or
        value['excluded_records']==0 and value['excluded_observations']!=0):
        raise ValueError('Invalid index reference exclusion metadata.')
    return {'exclude_sequence_sha256':hashes}


def _description_row(entry,revision,reference_selection=None):
    data={'library_revision':revision,**entry}
    if reference_selection is not None:data['reference_selection']=reference_selection
    blurb='Source annotation; function unverified. '+json.dumps(data,sort_keys=True)
    return dict(sseqid=entry['id'],name=entry['name'],type=entry['engine_type'],blurb=blurb)


def _part_identity(construct):
    if len(construct.features)!=1:raise ValueError('Reference must contain exactly one part feature.')
    values=construct.features[0].qualifiers.get('library_part_sha256',[])
    if not isinstance(values,list) or len(values)!=1 or not isinstance(values[0],str):
        raise ValueError('Reference must contain exactly one library part SHA-256 identifier.')
    raw=values[0];digest=''.join(raw.split()).lower()
    if not re.fullmatch('[0-9a-f]{64}',digest):raise ValueError('Invalid library part SHA-256 identifier.')
    canonical=min(construct.sequence,str(Seq(construct.sequence).reverse_complement()))
    if construct.sequence!=canonical or hashlib.sha256(canonical.encode()).hexdigest()!=digest:
        raise ValueError('Library part SHA-256 does not match its canonical reference DNA.')
    return digest,raw


def _verify_part_identities(manifest,root):
    records=read_bytes((root/'references.gb').read_bytes(),'references.gb')
    if manifest['schema_version']==5:
        snapshot=json.loads((root/'references.json').read_text())
        if (not isinstance(snapshot,dict) or snapshot.get('schema_version')!=1 or snapshot.get('reference_policy')!=manifest['reference_policy'] or
            library.metadata_revision(snapshot)!=manifest['metadata_revision']):
            raise ValueError('Structured reference metadata revision mismatch.')
        if snapshot.get('selection')!=manifest.get('reference_selection'):
            raise ValueError('Index reference exclusions differ from the structured snapshot.')
        exact=[from_dict(c) for c in snapshot['records']]
        if [c.to_dict() for c in exact]!=snapshot['records']:
            raise ValueError('Structured reference record metadata is inconsistent with its DNA/model.')
        for c in exact:
            q=c.features[0].qualifiers;selection=manifest.get('reference_selection')
            if selection:
                if q.get('library_sel_policy')!=[selection['policy']] or q.get('library_excluded_sha')!=selection['excluded_sequence_sha256']:
                    raise ValueError('Reference exclusion qualifiers differ from the recorded selection.')
            elif 'library_sel_policy' in q or 'library_excluded_sha' in q:
                raise ValueError('Reference exclusion qualifiers have no recorded selection.')
        def shape(c):return _part_identity(c)[0],c.sequence,c.features[0].strand
        if [shape(c) for c in records]!=[shape(c) for c in exact]:
            raise ValueError('Structured reference DNA differs from the GenBank snapshot.')
        records=exact
    expected={f'part_{i:06d}':(*_part_identity(c),c) for i,c in enumerate(records,1)}
    seen=set()
    for entry in manifest['entries']+manifest['skipped']:
        key=entry['id']
        if key in seen or key not in expected:raise ValueError('Index part identity mapping is duplicated or unknown.')
        seen.add(key);digest,raw,c=expected[key]
        if (entry.get('part_sha256')!=digest or entry.get('part_sha256_raw')!=raw or
            entry.get('source_orientation')!=c.features[0].strand):
            raise ValueError('Index part identity does not match the recorded reference DNA and qualifier.')
        if manifest['schema_version']==5 and any(entry.get(k)!=v for k,v in _metadata_fields(c).items()):
            raise ValueError('Index metadata differs from its structured source snapshot.')
    if seen!=set(expected):raise ValueError('Index part identity mapping is incomplete.')
    search_records=read_bytes((root/'parts.fasta').read_bytes(),'parts.fasta')
    indexed={e['id'] for e in manifest['entries']};seen=set()
    for query in search_records:
        key=query.name
        if key in seen or key not in indexed:raise ValueError('Search part identity mapping is duplicated or unknown.')
        seen.add(key);c=expected[key][2]
        sequence=c.sequence if c.features[0].strand==1 else str(Seq(c.sequence).reverse_complement())
        if query.sequence!=sequence:raise ValueError('Search part identity does not match the reference DNA orientation.')
    if seen!=indexed:raise ValueError('Search part identity mapping is incomplete.')
    if manifest['schema_version']==5:
        with (root/'descriptions.csv').open(newline='') as stream:rows=list(csv.DictReader(stream))
        if rows!=[_description_row(e,manifest['reference_revision'],manifest.get('reference_selection')) for e in manifest['entries']]:
            raise ValueError('Search description metadata differs from its structured source snapshot.')


def _sha(path):
    digest=hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda:stream.read(1024*1024),b''):digest.update(block)
    return digest.hexdigest()


def _fingerprint(manifest):
    keys=('schema_version','reference_revision','reference_policy','selection_policy','engine_version',
          'method','config','entries','skipped','files')
    if manifest['schema_version']>=2:keys+=('profile',)
    if manifest['schema_version']>=3:keys+=('search_type_policy',)
    if manifest['schema_version']>=4:keys+=('part_identity_policy',)
    if manifest['schema_version']==5:keys+=('metadata_policy','metadata_revision')
    if 'reference_selection' in manifest:keys+=('reference_selection',)
    return hashlib.sha256(json.dumps({k:manifest[k] for k in keys},sort_keys=True).encode()).hexdigest()


def index_status(directory,*,check_current=False,path=None):
    """Verify recorded bytes and metadata; this does not execute an annotation query."""
    root=Path(directory).resolve();result={'ready':False,'files_checked':0,'bytes_checked':0,
        'part_identity':'not_verified',
        'reference_metadata':'not_verified',
        'freshness':'not_checked','freshness_reason':'Current library comparison was not requested.'}
    try:
        m=json.loads((root/'manifest.json').read_text())
        if not isinstance(m,dict):raise ValueError('Index manifest must be a JSON object.')
        if m.get('schema_version') not in (1,2,3,4,5) or m.get('status')!='ready':raise ValueError('Index build is not ready.')
        reference_options=_reference_options(m)
        profile='source' if m['schema_version']==1 else m.get('profile')
        if m['schema_version']>=2 and (profile not in PROFILES or m.get('selection_policy')!=PROFILES[profile]):
            raise ValueError('Index profile and selection policy are inconsistent.')
        if m['schema_version']>=3 and m.get('search_type_policy')!=SEARCH_TYPE_POLICY:
            raise ValueError('Index search type policy is unsupported.')
        if m['schema_version']>=4 and m.get('part_identity_policy')!=PART_IDENTITY_POLICY:
            raise ValueError('Index part identity policy is unsupported.')
        if m['schema_version']>=4 and (not isinstance(m.get('files'),dict) or
                                      not {'references.gb','parts.fasta'} <= m['files'].keys()):
            raise ValueError('Index reference snapshot is missing from its integrity manifest.')
        if m['schema_version']==5 and (m.get('metadata_policy')!=METADATA_POLICY or
                                      not {'references.json','descriptions.csv'} <= m['files'].keys()):
            raise ValueError('Index structured metadata policy or snapshot is missing.')
        if m.get('config')!='databases.yml' or m['config'] not in m.get('files',{}):raise ValueError('Index configuration is missing.')
        for name,file_path,expected in engine._database_files(m,str(root)):
            if _sha(file_path)!=expected:raise ValueError('Index checksum mismatch: '+name)
            result['files_checked']+=1;result['bytes_checked']+=file_path.stat().st_size
        if _fingerprint(m)!=m.get('index_fingerprint'):raise ValueError('Index manifest fingerprint mismatch.')
        if m['schema_version']>=4:
            _verify_part_identities(m,root)
            result['part_identity']='verified'
        if m['schema_version']==5:result['reference_metadata']='verified'
        if reference_options:result['reference_selection']=m['reference_selection']
        result.update(ready=True,index_fingerprint=m['index_fingerprint'],reference_revision=m['reference_revision'],
                      engine_version=m['engine_version'],reference_policy=m['reference_policy'],
                      entries=len(m['entries']),skipped=len(m['skipped']),profile=profile,config=str(root/m['config']),
                      search_type_policy=m.get('search_type_policy') if m['schema_version']>=3 else 'source-type-passthrough-v1',
                      part_identity_policy=m.get('part_identity_policy') if m['schema_version']>=4 else 'legacy-unchecked',
                      metadata_policy=m.get('metadata_policy','legacy-genbank'),metadata_revision=m.get('metadata_revision'),
                      reason='Recorded index files and provenance passed verification; query behavior is checked separately.')
    except (OSError,ValueError,KeyError,TypeError) as exc:result['reason']=str(exc)
    if check_current:
        if not result['ready']:
            result['freshness_reason']='Verify index integrity before comparing the current library.'
        else:
            try:
                _,revision,snapshot=library.reference_export(path,**reference_options)
                current=revision==result['reference_revision']
                if m['schema_version']==5:
                    metadata=library.metadata_revision(snapshot)
                    result['current_metadata_revision']=metadata
                    current=current and metadata==m['metadata_revision']
                result.update(current_reference_revision=revision,freshness='current' if current else 'stale',
                    freshness_reason=('Recorded reference snapshot matches the current eligible library export.' if current else
                                      'Current eligible library export differs; build a new snapshot to include its changes.'))
            except (OSError,ValueError,sqlite3.Error) as exc:
                result.update(freshness='unavailable',freshness_reason='Current library comparison unavailable: '+str(exc))
    return result


def build_index(directory,path=None,timeout=180,*,profile='source',exclude_sequence_sha256=()):
    if timeout<=0:raise ValueError('Index build timeout must be positive.')
    if profile not in PROFILES:raise ValueError('Unknown index profile: '+str(profile))
    raw,revision,snapshot=(library.reference_export(path) if exclude_sequence_sha256==() else
                           library.reference_export(path,exclude_sequence_sha256=exclude_sequence_sha256))
    records=[from_dict(c) for c in snapshot['records']];entries=[];skipped=[];sequences=[]
    for i,c in enumerate(records,1):
        digest,raw_digest=_part_identity(c)
        f=c.features[0];q=f.qualifiers
        entry={'id':f'part_{i:06d}','part_sha256':digest,'part_sha256_raw':raw_digest,
               'source_orientation':f.strand,**_metadata_fields(c)}
        # makedb's CSV has a type column but no regulatory_class column. Encode
        # an equivalent engine type only for explicit source semantics, never a
        # label heuristic or a manual display-role assignment. Keep source type.
        converted=(f.type=='regulatory' and entry['role_resolution']=='source-semantics' and f.role in REGULATORY_TYPES)
        entry.update(engine_type=REGULATORY_TYPES[f.role] if converted else f.type,
                     engine_type_basis='explicit-source-regulatory-role' if converted else 'source-type-passthrough')
        issues=[]
        if q.get('library_strand_issue')==['true']:issues.append('library_strand_issue')
        if q.get('library_role_issue')==['true'] and entry['role_resolution']!='source-semantics':issues.append('library_role_issue')
        if profile=='parts' and f.role in CONTEXT_ROLES:issues.append('context_role_excluded_by_parts_profile')
        if issues:
            skipped.append({**entry,'reasons':issues});continue
        sequence=c.sequence if f.strand==1 else str(Seq(c.sequence).reverse_complement())
        sequences.append(sequence);entries.append(entry)
    if not entries:raise ValueError('No conflict-free eligible source references remain for the selected index profile.')
    exe=engine.executable()
    if not exe:raise ValueError('pLannotate is not installed.')
    env=engine.environment(exe)
    if not shutil.which('makeblastdb',path=env['PATH']):raise ValueError('Missing index builder: makeblastdb.')
    try:version=subprocess.run([exe,'--version'],env=env,capture_output=True,text=True,timeout=20,check=False)
    except subprocess.TimeoutExpired as exc:raise ValueError('pLannotate version check timed out.') from exc
    if version.returncode:raise ValueError('Cannot read pLannotate version: '+(version.stderr or version.stdout)[-500:])
    if not version.stdout.strip():raise ValueError('pLannotate did not report a version.')
    root=Path(directory).resolve();root.mkdir(parents=True,exist_ok=False)
    m={'schema_version':5,'status':'building','created_utc':datetime.now(timezone.utc).isoformat(),
       'reference_revision':revision,'reference_policy':library.REFERENCE_POLICY,'selection_policy':PROFILES[profile],'profile':profile,
       'search_type_policy':SEARCH_TYPE_POLICY,
       'part_identity_policy':PART_IDENTITY_POLICY,
       'metadata_policy':METADATA_POLICY,'metadata_revision':library.metadata_revision(snapshot),
       'engine_version':version.stdout.splitlines()[0].strip(),'method':'blastn','config':'databases.yml',
       'entries':entries,'skipped':skipped}
    if 'selection' in snapshot:m['reference_selection']=snapshot['selection']
    manifest=root/'manifest.json'
    def save():manifest.write_text(json.dumps(m,indent=2))
    save()
    try:
        (root/'references.gb').write_bytes(raw)
        (root/'references.json').write_text(json.dumps(snapshot,indent=2,ensure_ascii=False))
        with (root/'parts.fasta').open('w') as fasta:
            for e,sequence in zip(entries,sequences):fasta.write('>'+e['id']+'\n'+sequence+'\n')
        with (root/'descriptions.csv').open('w',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=['sseqid','name','type','blurb']);writer.writeheader()
            for e in entries:
                writer.writerow(_description_row(e,revision,m.get('reference_selection')))
        command=[exe,'makedb','-i',str(root/'parts.fasta'),'-n','auraconstruct','-m','blastn',
                 '-c',str(root/'descriptions.csv'),'-o',str(root),'--no-builtins']
        try:result=subprocess.run(command,env=env,capture_output=True,text=True,timeout=timeout,check=False)
        except subprocess.TimeoutExpired as exc:raise ValueError(f'pLannotate index build exceeded {timeout} seconds.') from exc
        (root/'build.log').write_text(result.stdout+'\n'+result.stderr)
        if result.returncode:raise ValueError('pLannotate index build failed: '+(result.stderr or result.stdout)[-1000:])
        if not (root/'databases.yml').is_file() or not list(root.rglob('*.nsq')) or not list(root.rglob('*.db')):
            raise ValueError('Index builder did not produce configuration, nucleotide index and descriptions database.')
        m['files']={}
        for p in sorted(root.rglob('*')):
            if not p.is_file() or p.name in ('manifest.json','build.log'):continue
            if p.is_symlink() or not p.resolve().is_relative_to(root):raise ValueError('Index output resolves outside its bundle.')
            m['files'][str(p.relative_to(root))]={'sha256':_sha(p),'bytes':p.stat().st_size}
        m.update(status='ready',finished_utc=datetime.now(timezone.utc).isoformat())
        m['index_fingerprint']=_fingerprint(m);save()
        verified=index_status(root)
        if not verified['ready']:raise ValueError(verified['reason'])
        return verified
    except Exception as exc:
        m.update(status='failed',error=str(exc),finished_utc=datetime.now(timezone.utc).isoformat());save();raise
