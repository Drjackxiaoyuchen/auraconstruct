"""Private search indexes bind record exclusions to their frozen reference pool."""
import csv
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from auraconstruct import library,library_index
from auraconstruct.model import Construct,Feature
from auraconstruct.sequence_io import to_genbank

DNA='TTGCGTACCGTATGCAAGTC'


def add(db,name,sequence):
    c=Construct(name,name,sequence,'linear',[Feature('f',name,'CDS','cds',[[0,20]],1)],name+'.gb','genbank')
    library.ingest(to_genbank(c),name+'.gb',source_url='https://example.org/'+name,license_notice=name+' terms',path=db)


@pytest.fixture
def indexed(tmp_path,monkeypatch):
    db=tmp_path/'library.db';add(db,'excluded',DNA);add(db,'retained',DNA+'AAAA')
    monkeypatch.setattr(library_index.engine,'executable',lambda:'/fake/bin/plannotate')
    monkeypatch.setattr(library_index.shutil,'which',lambda *a,**k:'/fake/bin/makeblastdb')
    def run(args,**kwargs):
        if '--version' in args:return SimpleNamespace(returncode=0,stdout='pLannotate 2.0.0\n',stderr='')
        root=Path(args[args.index('-o')+1]);assert '--no-builtins' in args
        for name in ('auraconstruct.nsq','auraconstruct.db','databases.yml'):(root/name).write_text('mock artifact')
        return SimpleNamespace(returncode=0,stdout='mock built',stderr='')
    monkeypatch.setattr(library_index.subprocess,'run',run)
    out=tmp_path/'index';digest=hashlib.sha256(DNA.encode()).hexdigest()
    result=library_index.build_index(out,db,exclude_sequence_sha256=[digest],profile='parts')
    assert result['ready'];return db,out,digest


def test_filtered_index_freezes_only_retained_metadata_and_checks_freshness_under_same_mask(indexed):
    db,out,digest=indexed;m=json.loads((out/'manifest.json').read_text());snapshot=json.loads((out/'references.json').read_text())
    expected=dict(policy=library.SELECTION_POLICY,excluded_sequence_sha256=[digest],excluded_records=1,excluded_observations=1)
    assert m['reference_selection']==snapshot['selection']==expected
    assert m['entries'][0]['aliases']==['retained'] and m['entries'][0]['source_urls']==['https://example.org/retained']
    with (out/'descriptions.csv').open(newline='') as stream:description=next(csv.DictReader(stream))['blurb']
    claim=json.loads(description.split('unverified. ',1)[1]);assert claim['reference_selection']==expected
    checked=library_index.index_status(out,check_current=True,path=db)
    assert checked['ready'] and checked['reference_metadata']=='verified' and checked['freshness']=='current' and checked['reference_selection']==expected
    add(db,'new_retained',DNA+'CCCC');after=library_index.index_status(out,check_current=True,path=db)
    assert after['ready'] and after['freshness']=='stale'


def test_new_identical_excluded_record_changes_audit_freshness_even_if_reference_dna_is_unchanged(indexed):
    db,out,_=indexed;before=library_index.index_status(out,check_current=True,path=db);add(db,'another_excluded',DNA)
    after=library_index.index_status(out,check_current=True,path=db)
    assert after['ready'] and after['freshness']=='stale' and before['reference_revision']==after['current_reference_revision']
    assert before['metadata_revision']!=after['current_metadata_revision']


@pytest.mark.parametrize('change',['hash','count','missing','future','bool_count','order','legacy'])
def test_selection_tampering_cannot_be_hidden_by_recomputing_manifest_fingerprint(indexed,change):
    _,out,digest=indexed;p=out/'manifest.json';m=json.loads(p.read_text())
    if change=='hash':m['reference_selection']['excluded_sequence_sha256']=['a'*64]
    elif change=='count':m['reference_selection']['excluded_records']=2
    elif change=='missing':m.pop('reference_selection')
    elif change=='future':m['reference_selection']['policy']='unsupported-policy'
    elif change=='bool_count':m['reference_selection']['excluded_records']=True
    elif change=='order':m['reference_selection']['excluded_sequence_sha256']=[digest,digest]
    elif change=='legacy':m['schema_version']=4
    m['index_fingerprint']=library_index._fingerprint(m);p.write_text(json.dumps(m))
    checked=library_index.index_status(out);assert not checked['ready'] and ('exclusion' in checked['reason'] or 'selection' in checked['reason'])


def test_description_selection_claim_is_verified_even_after_rehashing_artifact(indexed):
    _,out,_=indexed;p=out/'descriptions.csv'
    with p.open(newline='') as stream:rows=list(csv.DictReader(stream))
    data=json.loads(rows[0]['blurb'].split('unverified. ',1)[1]);data.pop('reference_selection');rows[0]['blurb']='Source annotation; function unverified. '+json.dumps(data,sort_keys=True)
    with p.open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=['sseqid','name','type','blurb']);writer.writeheader();writer.writerows(rows)
    manifest=out/'manifest.json';m=json.loads(manifest.read_text());m['files']['descriptions.csv']={'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'bytes':p.stat().st_size};m['index_fingerprint']=library_index._fingerprint(m);manifest.write_text(json.dumps(m))
    assert 'description metadata differs' in library_index.index_status(out)['reason']


def test_filtered_builder_cli_passes_explicit_masks_and_preserves_audit_output(tmp_path,monkeypatch,capsys):
    from auraconstruct.cli import main
    digest=hashlib.sha256(DNA.encode()).hexdigest();captured={}
    def build(directory,path,timeout,*,profile,exclude_sequence_sha256):
        captured.update(profile=profile,hashes=exclude_sequence_sha256);return {'ready':True,'reference_selection':{'excluded_sequence_sha256':exclude_sequence_sha256}}
    monkeypatch.setattr(library_index,'build_index',build);monkeypatch.setattr('sys.argv',['auraconstruct','library','build-index','-o',str(tmp_path/'out'),'--profile','parts','--exclude-sequence-sha256',digest])
    main();assert captured=={'profile':'parts','hashes':[digest]} and json.loads(capsys.readouterr().out)['reference_selection']['excluded_sequence_sha256']==[digest]


def test_invalid_exclusion_or_empty_pool_stops_before_external_builder(tmp_path,monkeypatch):
    db=tmp_path/'library.db';add(db,'only',DNA)
    monkeypatch.setattr(library_index.engine,'executable',lambda:pytest.fail('No builder should run.'))
    for hashes in (['bad'],[hashlib.sha256(DNA.encode()).hexdigest()]):
        with pytest.raises(ValueError):library_index.build_index(tmp_path/'out',db,exclude_sequence_sha256=hashes)
        assert not (tmp_path/'out').exists()
