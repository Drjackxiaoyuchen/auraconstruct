from pathlib import Path
from types import SimpleNamespace
import json
import subprocess
import hashlib
import csv

import pytest

from auraconstruct import library_index,library
from auraconstruct.library import ingest,stats
from auraconstruct.model import Construct,Feature
from auraconstruct.sequence_io import to_genbank,read_bytes


def source():
    return Construct('source','source','TTGCGTACCGTATGCAAGTC','linear',[
        Feature('a','Part A','CDS','cds',[[0,20]],1)
    ],'source.gb','genbank')


def seeded(tmp_path):
    db=tmp_path/'library.db'
    ingest(to_genbank(source()),'source.gb',source_url='https://example.org/source',license_notice='test terms',path=db)
    return db


def fake_builder(monkeypatch,*,failure=False,timeout=False):
    monkeypatch.setattr(library_index.engine,'executable',lambda:'/fake/bin/plannotate')
    monkeypatch.setattr(library_index.shutil,'which',lambda *a,**k:'/fake/bin/makeblastdb')
    def run(args,**kwargs):
        if '--version' in args:return SimpleNamespace(returncode=0,stdout='pLannotate 2.0.0\n',stderr='')
        assert '--no-builtins' in args and args[args.index('-m')+1]=='blastn'
        assert kwargs['env']['PYTHONNOUSERSITE']=='1'
        if timeout:raise subprocess.TimeoutExpired(args,kwargs['timeout'])
        if failure:return SimpleNamespace(returncode=1,stdout='',stderr='builder failed')
        root=Path(args[args.index('-o')+1])
        for name in ('auraconstruct.nsq','auraconstruct.db','databases.yml'):(root/name).write_text('mock index artifact')
        return SimpleNamespace(returncode=0,stdout='mock build completed',stderr='')
    monkeypatch.setattr(library_index.subprocess,'run',run)


def test_private_builder_retains_biological_orientation_source_policy_and_snapshot(tmp_path,monkeypatch):
    db=seeded(tmp_path);before=stats(db);fake_builder(monkeypatch)
    out=tmp_path/'index';result=library_index.build_index(out,db)
    assert result['ready'] and result['entries']==1 and result['skipped']==0 and stats(db)==before
    m=json.loads((out/'manifest.json').read_text())
    assert m['entries'][0]['source_urls']==['https://example.org/source']
    assert m['entries'][0]['licenses']==['test terms'] and m['reference_policy']==library.REFERENCE_POLICY
    assert read_bytes((out/'parts.fasta').read_bytes(),'parts.fasta')[0].sequence==source().sequence
    assert len(m['index_fingerprint'])==len(m['reference_revision'])==64
    assert library_index.index_status(out)['ready']
    with pytest.raises(FileExistsError):library_index.build_index(out,db)


def test_index_readiness_rejects_modified_files_and_provenance(tmp_path,monkeypatch):
    db=seeded(tmp_path);fake_builder(monkeypatch);out=tmp_path/'index';library_index.build_index(out,db)
    path=out/'databases.yml';original=path.read_bytes();path.write_bytes(b'changed config')
    assert not library_index.index_status(out)['ready'] and 'checksum mismatch' in library_index.index_status(out)['reason']
    path.write_bytes(original)
    m=json.loads((out/'manifest.json').read_text());m['reference_revision']='0'*64;(out/'manifest.json').write_text(json.dumps(m))
    assert 'fingerprint mismatch' in library_index.index_status(out)['reason']


@pytest.mark.parametrize('mode',['failure','timeout'])
def test_failed_build_remains_auditable_and_not_ready(tmp_path,monkeypatch,mode):
    db=seeded(tmp_path);fake_builder(monkeypatch,failure=mode=='failure',timeout=mode=='timeout');out=tmp_path/'index'
    with pytest.raises(ValueError):library_index.build_index(out,db,timeout=1)
    m=json.loads((out/'manifest.json').read_text());assert m['status']=='failed' and m['error']
    assert not library_index.index_status(out)['ready'] and (out/'references.gb').exists()


def test_conflicting_reference_roles_are_retained_but_not_indexed(tmp_path):
    db=seeded(tmp_path);c=source();c.name='other';c.features[0].type='promoter';c.features[0].role='promoter'
    ingest(to_genbank(c),'other.gb',source_url='https://example.org/other',license_notice='test terms',path=db)
    with pytest.raises(ValueError,match='No conflict-free'):library_index.build_index(tmp_path/'index',db)
    assert stats(db)['observations']==2 and not (tmp_path/'index').exists()


def test_malformed_or_escaping_manifest_is_not_ready(tmp_path,monkeypatch):
    (tmp_path/'manifest.json').write_text('[]');assert not library_index.index_status(tmp_path)['ready']
    db=seeded(tmp_path);fake_builder(monkeypatch);out=tmp_path/'index';library_index.build_index(out,db)
    m=json.loads((out/'manifest.json').read_text());m['files']['../outside']={'sha256':'0'*64}
    (out/'manifest.json').write_text(json.dumps(m))
    assert 'unsafe file path' in library_index.index_status(out)['reason']


def test_index_status_cli_emits_nonzero_json_result_for_missing_bundle(tmp_path,monkeypatch,capsys):
    from auraconstruct.cli import main
    monkeypatch.setattr('sys.argv',['auraconstruct','library','index-status',str(tmp_path/'missing')])
    with pytest.raises(SystemExit) as exc:main()
    assert exc.value.code==1 and json.loads(capsys.readouterr().out)['ready'] is False


def test_index_keeps_resolved_context_alternatives_and_explicit_cds_type(tmp_path,monkeypatch):
    db=seeded(tmp_path);c=source();c.name='context';f=c.features[0]
    f.label='Gene context';f.type='gene';f.role='generic'
    ingest(to_genbank(c),'context.gb',source_url='https://example.org/context',license_notice='test terms',path=db)
    fake_builder(monkeypatch);out=tmp_path/'index';result=library_index.build_index(out,db)
    m=json.loads((out/'manifest.json').read_text());entry=m['entries'][0]
    assert result['entries']==1 and result['skipped']==0 and entry['type']=='CDS' and entry['role']=='cds'
    assert entry['role_resolution']=='source-semantics' and entry['role_alternatives']==['cds','generic']
    assert entry['type_alternatives']==['CDS','gene'] and stats(db)['observations']==2


@pytest.mark.parametrize('context_role',['generic','region','engineered_region'])
def test_parts_profile_audits_excluded_context_without_changing_source_snapshot(tmp_path,monkeypatch,context_role):
    db=seeded(tmp_path);c=source();c.sequence+='ACGATCGTAGCTAGTCAGCA';c.name='wrapped'
    c.features=[Feature('context','Broad context','misc_feature',context_role,[[0,40]],1)]
    ingest(to_genbank(c),'context.gb',source_url='https://example.org/context',license_notice='context terms',path=db)
    before=stats(db);fake_builder(monkeypatch)
    full=tmp_path/'source';parts=tmp_path/'parts'
    assert library_index.build_index(full,db)['entries']==2
    result=library_index.build_index(parts,db,profile='parts')
    m=json.loads((parts/'manifest.json').read_text())
    assert result['profile']=='parts' and result['entries']==1 and result['skipped']==1
    assert m['entries'][0]['type']=='CDS' and m['skipped'][0]['role']==context_role
    assert m['skipped'][0]['source_urls']==['https://example.org/context']
    assert m['skipped'][0]['reasons']==['context_role_excluded_by_parts_profile']
    assert (full/'references.gb').read_bytes()==(parts/'references.gb').read_bytes()
    assert stats(db)==before


def test_legacy_schema_one_index_still_verifies_and_new_profile_is_integrity_checked(tmp_path,monkeypatch):
    db=seeded(tmp_path);fake_builder(monkeypatch);out=tmp_path/'index';library_index.build_index(out,db)
    path=out/'manifest.json';m=json.loads(path.read_text());original=json.loads(path.read_text())
    m['profile']='parts';m['selection_policy']=library_index.PROFILES['parts'];path.write_text(json.dumps(m))
    assert 'fingerprint mismatch' in library_index.index_status(out)['reason']
    # Reconstruct a v0.7.1 manifest using its recorded hash contract, without a profile.
    m=original;m['schema_version']=1;m.pop('profile')
    keys=('schema_version','reference_revision','reference_policy','selection_policy','engine_version','method','config','entries','skipped','files')
    m['index_fingerprint']=hashlib.sha256(json.dumps({k:m[k] for k in keys},sort_keys=True).encode()).hexdigest()
    path.write_text(json.dumps(m))
    assert library_index.index_status(out)['ready'] and library_index.index_status(out)['profile']=='source'


def test_parts_profile_keeps_conflicts_excluded_and_rejects_empty_or_unknown_selection(tmp_path):
    db=seeded(tmp_path);c=source();c.name='other';c.features[0].type='promoter';c.features[0].role='promoter'
    ingest(to_genbank(c),'other.gb',source_url='https://example.org/other',license_notice='test',path=db)
    with pytest.raises(ValueError,match='No conflict-free'):library_index.build_index(tmp_path/'empty',db,profile='parts')
    with pytest.raises(ValueError,match='Unknown index profile'):library_index.build_index(tmp_path/'bad',db,profile='unknown')
    assert not (tmp_path/'empty').exists() and not (tmp_path/'bad').exists()


def test_index_builder_cli_passes_explicit_parts_profile(tmp_path,monkeypatch,capsys):
    from auraconstruct.cli import main
    captured={}
    def build(directory,path,timeout,*,profile):
        captured.update(directory=directory,path=path,timeout=timeout,profile=profile)
        return {'ready':True,'profile':profile}
    monkeypatch.setattr(library_index,'build_index',build)
    monkeypatch.setattr('sys.argv',['auraconstruct','library','build-index','-o',str(tmp_path/'out'),'--profile','parts'])
    main()
    assert captured['profile']=='parts' and json.loads(capsys.readouterr().out)['profile']=='parts'


def test_freshness_is_separate_from_integrity_and_includes_source_context_changes(tmp_path,monkeypatch):
    db=seeded(tmp_path);fake_builder(monkeypatch);out=tmp_path/'index';library_index.build_index(out,db,profile='parts')
    before=stats(db);manifest=(out/'manifest.json').read_bytes()
    checked=library_index.index_status(out,check_current=True,path=db)
    assert checked['ready'] and checked['freshness']=='current'
    assert checked['current_reference_revision']==checked['reference_revision']
    # A new URL/terms observation changes reference provenance without new parts.
    ingest(to_genbank(source()),'same.gb',source_url='https://example.org/new-context',license_notice='new terms',path=db)
    assert stats(db)==before
    checked=library_index.index_status(out,check_current=True,path=db)
    assert checked['ready'] and checked['freshness']=='stale'
    assert checked['current_reference_revision']!=checked['reference_revision']
    assert (out/'manifest.json').read_bytes()==manifest


def test_default_status_does_not_open_current_library(tmp_path,monkeypatch):
    db=seeded(tmp_path);fake_builder(monkeypatch);out=tmp_path/'index';library_index.build_index(out,db)
    def unexpected(*a,**k):raise AssertionError('No current library comparison requested.')
    monkeypatch.setattr(library,'reference_genbank',unexpected)
    checked=library_index.index_status(out)
    assert checked['ready'] and checked['freshness']=='not_checked' and 'current_reference_revision' not in checked


@pytest.mark.parametrize('mode',['missing','empty','corrupt'])
def test_unavailable_current_library_never_invalidates_verified_snapshot_or_creates_library(tmp_path,monkeypatch,mode):
    db=seeded(tmp_path);fake_builder(monkeypatch);out=tmp_path/'index';library_index.build_index(out,db)
    other=tmp_path/'other.db'
    if mode=='empty':library._connect(other).close()
    if mode=='corrupt':other.write_bytes(b'not a SQLite database')
    checked=library_index.index_status(out,check_current=True,path=other)
    assert checked['ready'] and checked['freshness']=='unavailable'
    assert 'current_reference_revision' not in checked
    if mode=='missing':assert not other.exists()


def test_invalid_index_is_not_compared_against_current_library(tmp_path,monkeypatch):
    def unexpected(*a,**k):raise AssertionError('Do not compare an unverified bundle.')
    monkeypatch.setattr(library,'reference_genbank',unexpected)
    checked=library_index.index_status(tmp_path/'missing',check_current=True)
    assert not checked['ready'] and checked['freshness']=='not_checked'
    assert 'integrity' in checked['freshness_reason']


def test_index_status_cli_reports_stale_snapshot_without_confusing_integrity_exit_status(tmp_path,monkeypatch,capsys):
    from auraconstruct.cli import main
    db=seeded(tmp_path);fake_builder(monkeypatch);out=tmp_path/'index';library_index.build_index(out,db)
    ingest(to_genbank(source()),'same.gb',source_url='https://example.org/new',license_notice='new terms',path=db)
    monkeypatch.setattr('sys.argv',['auraconstruct','library','index-status',str(out),'--check-current-library','--db',str(db)])
    main();result=json.loads(capsys.readouterr().out)
    assert result['ready'] and result['freshness']=='stale'


@pytest.mark.parametrize('regulatory_class,role,engine_type',[
    ('promoter','promoter','promoter'),('terminator','terminator','terminator'),
    ('ribosome_binding_site','rbs','RBS'),('operator','operator','operator'),
    ('polyA_signal_sequence','polya','polyA_signal'),
])
def test_explicit_regulatory_semantics_survive_csv_without_rewriting_source(tmp_path,monkeypatch,regulatory_class,role,engine_type):
    c=source();f=c.features[0];f.label='Neutral source label';f.type='regulatory';f.role=role
    f.qualifiers={'regulatory_class':[regulatory_class]};db=tmp_path/'library.db'
    ingest(to_genbank(c),'source.gb',source_url='https://example.org/typed-source',license_notice='test terms',path=db)
    raw,revision=library.reference_genbank(db);before=stats(db);fake_builder(monkeypatch)
    out=tmp_path/'index';library_index.build_index(out,db,profile='parts')
    m=json.loads((out/'manifest.json').read_text());entry=m['entries'][0]
    assert m['schema_version']==5 and m['search_type_policy']==library_index.SEARCH_TYPE_POLICY
    assert entry['type']=='regulatory' and entry['engine_type']==engine_type and entry['engine_type_basis']=='explicit-source-regulatory-role'
    with (out/'descriptions.csv').open() as stream:row=next(csv.DictReader(stream))
    assert row['type']==engine_type and '"type": "regulatory"' in row['blurb'] and '"engine_type": "'+engine_type+'"' in row['blurb']
    # This identity binds the transformed engine metadata to the reference entry.
    assert row['sseqid']==entry['id'] and entry['part_sha256'] in row['blurb']
    assert (out/'references.gb').read_bytes()==raw and library.reference_genbank(db)==(raw,revision) and stats(db)==before
    assert read_bytes(raw,'references.gb')[0].features[0].type=='regulatory'


def test_label_only_or_manual_regulatory_role_is_not_promoted(tmp_path,monkeypatch):
    c=source();f=c.features[0];f.label='T7 terminator';f.type='regulatory';f.role='terminator';f.role_source='user-assigned'
    db=tmp_path/'library.db';ingest(to_genbank(c),'source.gb',source_url='https://example.org/label-only',license_notice='test',path=db)
    fake_builder(monkeypatch);out=tmp_path/'index';library_index.build_index(out,db,profile='parts')
    entry=json.loads((out/'manifest.json').read_text())['entries'][0]
    assert entry['role_resolution']=='consensus' and entry['engine_type']=='regulatory' and entry['engine_type_basis']=='source-type-passthrough'


def test_schema_two_retains_its_hash_contract_and_new_type_policy_is_verified(tmp_path,monkeypatch):
    db=seeded(tmp_path);fake_builder(monkeypatch);out=tmp_path/'index';library_index.build_index(out,db)
    path=out/'manifest.json';m=json.loads(path.read_text());original=json.loads(path.read_text())
    m['search_type_policy']='unrecognized';path.write_text(json.dumps(m))
    assert not library_index.index_status(out)['ready']
    m=json.loads(json.dumps(original));m['entries'][0]['engine_type']='terminator';path.write_text(json.dumps(m))
    assert 'fingerprint mismatch' in library_index.index_status(out)['reason']
    m=json.loads(json.dumps(original));m['schema_version']=2;m.pop('search_type_policy')
    for entry in m['entries']+m['skipped']:
        entry.pop('engine_type',None);entry.pop('engine_type_basis',None)
    keys=('schema_version','reference_revision','reference_policy','selection_policy','engine_version','method','config','entries','skipped','files','profile')
    m['index_fingerprint']=hashlib.sha256(json.dumps({k:m[k] for k in keys},sort_keys=True).encode()).hexdigest();path.write_text(json.dumps(m))
    checked=library_index.index_status(out)
    assert checked['ready'] and checked['search_type_policy']=='source-type-passthrough-v1'


def test_wrapped_hash_is_normalized_and_bound_to_canonical_dna_without_editing_source(tmp_path,monkeypatch):
    db=seeded(tmp_path);before=stats(db);raw,revision=library.reference_genbank(db)
    parsed=read_bytes(raw,'references.gb')[0];recorded=parsed.features[0].qualifiers['library_part_sha256'][0]
    assert len(recorded)>64 and len(''.join(recorded.split()))==64 # real GenBank wrap roundtrip
    fake_builder(monkeypatch);out=tmp_path/'index';checked=library_index.build_index(out,db)
    m=json.loads((out/'manifest.json').read_text());entry=m['entries'][0]
    assert entry['part_sha256']==hashlib.sha256(parsed.sequence.encode()).hexdigest()
    assert entry['part_sha256_raw']==''.join(recorded.split()) and checked['part_identity']=='verified'
    with (out/'descriptions.csv').open() as stream:row=next(csv.DictReader(stream))
    assert json.loads(row['blurb'].split('unverified. ',1)[1])['part_sha256']==entry['part_sha256']
    assert (out/'references.gb').read_bytes()==raw and library.reference_genbank(db)==(raw,revision) and stats(db)==before


@pytest.mark.parametrize('values',[[],['not-a-hash'],['0'*64],['0'*64,'1'*64]])
def test_invalid_or_dna_mismatched_reference_identity_fails_before_builder(tmp_path,monkeypatch,values):
    db=seeded(tmp_path);raw,revision,snapshot=library.reference_export(db)
    snapshot['records'][0]['features'][0]['qualifiers']['library_part_sha256']=values
    monkeypatch.setattr(library,'reference_export',lambda path:(raw,revision,snapshot))
    monkeypatch.setattr(library_index.engine,'executable',lambda:pytest.fail('Invalid identity must fail before engine use.'))
    with pytest.raises(ValueError,match='SHA-256'):library_index.build_index(tmp_path/'index',db)
    assert not (tmp_path/'index').exists()


def test_identity_check_rejects_inconsistent_mapping_even_with_recomputed_manifest_fingerprint(tmp_path,monkeypatch):
    db=seeded(tmp_path);fake_builder(monkeypatch);out=tmp_path/'index';library_index.build_index(out,db)
    path=out/'manifest.json';original=json.loads(path.read_text())
    for change in ('hash','duplicate','missing'):
        m=json.loads(json.dumps(original))
        if change=='hash':m['entries'][0]['part_sha256']='0'*64
        elif change=='duplicate':m['entries'].append(m['entries'][0])
        else:m['entries']=[]
        m['index_fingerprint']=library_index._fingerprint(m);path.write_text(json.dumps(m))
        checked=library_index.index_status(out)
        assert not checked['ready'] and checked['part_identity']=='not_verified' and 'identity' in checked['reason']


def test_schema_three_bytes_still_verify_without_claiming_new_identity_validation(tmp_path,monkeypatch):
    db=seeded(tmp_path);fake_builder(monkeypatch);out=tmp_path/'index';library_index.build_index(out,db)
    path=out/'manifest.json';m=json.loads(path.read_text());m['schema_version']=3;m.pop('part_identity_policy')
    m['index_fingerprint']=library_index._fingerprint(m);path.write_text(json.dumps(m))
    checked=library_index.index_status(out)
    assert checked['ready'] and checked['part_identity']=='not_verified' and checked['part_identity_policy']=='legacy-unchecked'


def test_identity_validation_includes_search_fasta_even_when_file_hashes_are_recomputed(tmp_path,monkeypatch):
    db=seeded(tmp_path);fake_builder(monkeypatch);out=tmp_path/'index';library_index.build_index(out,db)
    path=out/'manifest.json';m=json.loads(path.read_text());fasta=out/'parts.fasta'
    text=fasta.read_text();header,sequence=text.strip().split('\n');sequence=('A' if sequence[0]!='A' else 'C')+sequence[1:]
    fasta.write_text(header+'\n'+sequence+'\n')
    m['files']['parts.fasta']={'sha256':hashlib.sha256(fasta.read_bytes()).hexdigest(),'bytes':fasta.stat().st_size}
    m['index_fingerprint']=library_index._fingerprint(m);path.write_text(json.dumps(m))
    checked=library_index.index_status(out)
    assert not checked['ready'] and checked['part_identity']=='not_verified' and 'Search part identity' in checked['reason']


def test_structured_metadata_preserves_long_urls_and_exact_terms_through_builder(tmp_path,monkeypatch):
    db=tmp_path/'library.db';url='https://example.org/source/'+('long-path-'*24)
    terms='Local use only.  '+('Preserve β and two  spaces. '*12)
    ingest(to_genbank(source()),'source.gb',source_url=url,license_notice=terms,path=db)
    raw,revision,snapshot=library.reference_export(db);before=stats(db)
    assert read_bytes(raw,'ref.gb')[0].features[0].qualifiers['library_source_urls']!=[url]
    fake_builder(monkeypatch);out=tmp_path/'index';checked=library_index.build_index(out,db)
    saved=json.loads((out/'references.json').read_text());assert saved==snapshot
    m=json.loads((out/'manifest.json').read_text());entry=m['entries'][0]
    assert entry['source_urls']==[url] and entry['licenses']==[terms]
    with (out/'descriptions.csv').open() as stream:row=next(csv.DictReader(stream))
    metadata=json.loads(row['blurb'].split('unverified. ',1)[1]);assert metadata['source_urls']==[url] and metadata['licenses']==[terms]
    assert checked['reference_metadata']=='verified' and checked['part_identity']=='verified'
    assert library.reference_export(db)==(raw,revision,snapshot) and stats(db)==before


def test_metadata_entry_mismatch_is_rejected_and_metadata_only_changes_are_stale(tmp_path,monkeypatch):
    db=seeded(tmp_path);fake_builder(monkeypatch);out=tmp_path/'index';library_index.build_index(out,db)
    path=out/'manifest.json';m=json.loads(path.read_text());m['entries'][0]['licenses']=['different terms']
    m['index_fingerprint']=library_index._fingerprint(m);path.write_text(json.dumps(m))
    checked=library_index.index_status(out);assert not checked['ready'] and 'metadata differs' in checked['reason']
    sidecar=out/'references.json';snapshot=json.loads(sidecar.read_text())
    snapshot['records'][0]['features'][0]['qualifiers']['library_licenses']=['different terms'];sidecar.write_text(json.dumps(snapshot))
    m['metadata_revision']=library.metadata_revision(snapshot)
    m['files']['references.json']={'sha256':hashlib.sha256(sidecar.read_bytes()).hexdigest(),'bytes':sidecar.stat().st_size}
    m['index_fingerprint']=library_index._fingerprint(m);path.write_text(json.dumps(m))
    assert 'description metadata differs' in library_index.index_status(out)['reason']
    description=out/'descriptions.csv'
    with description.open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=['sseqid','name','type','blurb']);writer.writeheader()
        for e in m['entries']:writer.writerow(library_index._description_row(e,m['reference_revision']))
    m['files']['descriptions.csv']={'sha256':hashlib.sha256(description.read_bytes()).hexdigest(),'bytes':description.stat().st_size}
    m['index_fingerprint']=library_index._fingerprint(m);path.write_text(json.dumps(m))
    checked=library_index.index_status(out,check_current=True,path=db)
    assert checked['ready'] and checked['reference_metadata']=='verified' and checked['freshness']=='stale'
    assert checked['reference_revision']==checked['current_reference_revision'] and checked['metadata_revision']!=checked['current_metadata_revision']


def test_schema_four_identity_contract_still_verifies_without_structured_metadata_claim(tmp_path,monkeypatch):
    db=seeded(tmp_path);fake_builder(monkeypatch);out=tmp_path/'index';library_index.build_index(out,db)
    path=out/'manifest.json';m=json.loads(path.read_text());m['schema_version']=4;m.pop('metadata_policy');m.pop('metadata_revision')
    records=read_bytes((out/'references.gb').read_bytes(),'references.gb')
    for entry,c in zip(m['entries'],records):entry['part_sha256_raw']=c.features[0].qualifiers['library_part_sha256'][0]
    m['index_fingerprint']=library_index._fingerprint(m);path.write_text(json.dumps(m))
    checked=library_index.index_status(out)
    assert checked['ready'] and checked['part_identity']=='verified' and checked['reference_metadata']=='not_verified'
