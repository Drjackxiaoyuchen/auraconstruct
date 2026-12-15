"""Source-withheld library experiments must not borrow excluded record claims."""
from copy import deepcopy
import hashlib
import io
import json
import sqlite3
import sys
from zipfile import ZipFile
from xml.etree import ElementTree as ET

import pytest

from auraconstruct import library
from auraconstruct.cli import main
from auraconstruct.model import Construct,Feature
from auraconstruct.sequence_io import read_bytes,to_genbank
from auraconstruct.scene import build_pages
from auraconstruct.pptx import to_pptx

PART='TTGCGTACCGTATGCAAGTC'


def record(name,seq=PART,kind='CDS',role='cds',label=None):
    return Construct(name,name,seq,'linear',[Feature('f',label or name,kind,role,[[0,20]],1)],name+'.gb','genbank')


def add(db,c):return library.ingest(to_genbank(c),c.name+'.gb',source_url='https://example.org/'+c.name,license_notice=c.name+' terms',path=db)


def test_exclusions_recompute_labels_consensus_terms_and_counts_without_changing_storage(tmp_path):
    db=tmp_path/'library.db';excluded=record('excluded',kind='promoter',role='promoter');included=record('included',PART+'AAAA')
    add(db,excluded);add(db,included);digest=hashlib.sha256(excluded.sequence.encode()).hexdigest();before=library.stats(db);stored=db.read_bytes()
    original=library.reference_export(db);assert original[2]['records'][0]['features'][0]['role']=='generic'
    raw,revision,snapshot=library.reference_export(db,exclude_sequence_sha256=[digest.upper(),digest]);selection=snapshot['selection']
    assert selection==dict(policy=library.SELECTION_POLICY,excluded_sequence_sha256=[digest],excluded_records=1,excluded_observations=1)
    q=snapshot['records'][0]['features'][0]['qualifiers'];assert q['library_aliases']==['included'] and q['library_source_urls']==['https://example.org/included']
    assert q['library_licenses']==['included terms'] and q['library_excluded_sha']==[digest]
    assert snapshot['records'][0]['features'][0]['role']=='cds' and q['library_role_issue']==['false']
    assert revision!=original[1] and library.metadata_revision(snapshot)!=library.metadata_revision(original[2])
    assert library.stats(db)==before and db.read_bytes()==stored and library.reference_export(db)==original
    exported=read_bytes(raw,'references.gb')[0];assert [''.join(x.split()) for x in exported.features[0].qualifiers['library_excluded_sha']]==[digest]
    assert library.reference_genbank(db,exclude_sequence_sha256=[digest])==(raw,revision)


def test_all_identical_complete_sequences_are_excluded_across_distinct_raw_sources(tmp_path):
    db=tmp_path/'library.db';a=record('first');b=record('reformatted');add(db,a);add(db,b);add(db,record('other',PART+'CCCC'))
    digest=hashlib.sha256(PART.encode()).hexdigest();_,_,snap=library.reference_export(db,exclude_sequence_sha256=[digest])
    assert snap['selection']['excluded_records']==2 and snap['selection']['excluded_observations']==2
    assert snap['records'][0]['features'][0]['qualifiers']['library_aliases']==['other']


def test_multirecord_source_excludes_only_selected_records_and_preserves_other_observations(tmp_path):
    db=tmp_path/'library.db';raw=to_genbank(record('holdout'))+to_genbank(record('retained',PART+'GGGG'))
    library.ingest(raw,'multi.gb',source_url='https://example.org/multi',license_notice='source terms',path=db)
    _,_,snap=library.reference_export(db,exclude_sequence_sha256=[hashlib.sha256(PART.encode()).hexdigest()])
    assert snap['selection']['excluded_records']==1 and snap['records'][0]['features'][0]['qualifiers']['library_aliases']==['retained']
    assert snap['records'][0]['features'][0]['qualifiers']['library_source_urls']==['https://example.org/multi']


@pytest.mark.parametrize('hashes',[None,'a'*64,['bad'],['g'*64],['a'*63],[None]])
def test_invalid_masks_fail_without_creating_or_mutating_library(tmp_path,hashes):
    db=tmp_path/'missing.db'
    with pytest.raises(ValueError,match='SHA-256'):library.reference_export(db,exclude_sequence_sha256=hashes)
    assert not db.exists()


def test_empty_selection_result_fails_without_falling_back_to_self_references(tmp_path):
    db=tmp_path/'library.db';add(db,record('only'));before=db.read_bytes()
    with pytest.raises(ValueError,match='No references remain'):
        library.annotate_library(record('query'),db,exclude_sequence_sha256=[hashlib.sha256(PART.encode()).hexdigest()])
    assert db.read_bytes()==before


def test_inconsistent_stored_record_checksum_stops_exclusions_without_rewriting_evidence(tmp_path):
    db=tmp_path/'library.db';add(db,record('holdout'));add(db,record('other',PART+'AAAA'))
    with sqlite3.connect(db) as con:con.execute('UPDATE records SET sequence_sha256=? WHERE name=?',('0'*64,'holdout'))
    before=db.read_bytes()
    with pytest.raises(ValueError,match='checksum is inconsistent'):
        library.reference_export(db,exclude_sequence_sha256=[hashlib.sha256(PART.encode()).hexdigest()])
    assert db.read_bytes()==before


def test_unmatched_hash_is_explicit_and_does_not_claim_exclusion_or_group_related_sequences(tmp_path):
    db=tmp_path/'library.db';add(db,record('rotated',PART[1:]+PART[:1]));digest=hashlib.sha256(PART.encode()).hexdigest()
    before=library.reference_export(db);after=library.reference_export(db,exclude_sequence_sha256=[digest])
    assert after[2]['selection']['excluded_records']==after[2]['selection']['excluded_observations']==0
    assert before[1]!=after[1] and after[2]['records'][0]['features'][0]['qualifiers']['library_aliases']==['rotated']


def test_structured_matching_preserves_filtered_identity_old_hits_and_latest_selection(tmp_path):
    db=tmp_path/'library.db';add(db,record('holdout'));add(db,record('reference',PART+'AAAA'))
    query=Construct('q','q','CCCC'+PART+'GGGG','linear',[],'q.fa','fasta');before=deepcopy(query.to_dict());digest=hashlib.sha256(PART.encode()).hexdigest()
    result=library.annotate_library(query,db,exclude_sequence_sha256=[digest]);assert query.to_dict()==before and len(result.features)==1
    assert result.features[0].qualifiers['library_aliases']==['reference'] and result.features[0].source.startswith('exact-reference:')
    assert result.provenance['local_library_last_run']['selection']==result.provenance['local_library_selection']
    old_feature=deepcopy(result.features[0]);again=library.annotate_library(result,db)
    assert again.features[0]==old_feature and 'local_library_selection' not in again.provenance and 'selection' not in again.provenance['local_library_last_run']
    with ZipFile(io.BytesIO(to_pptx(build_pages(result)))) as z:
        notes=''.join(ET.fromstring(z.read('ppt/notesSlides/notesSlide1.xml')).itertext());assert library.SELECTION_POLICY in notes and digest in notes
    assert library._evidence(result.features[0].type,result.features[0].qualifiers,result.features[0].source)=='reference-match'


def test_cli_repeated_masks_return_audit_json_and_bad_mask_leaves_existing_file(tmp_path,monkeypatch,capsys):
    db=tmp_path/'library.db';add(db,record('holdout'));add(db,record('reference',PART+'AAAA'));out=tmp_path/'ref.gb';digest=hashlib.sha256(PART.encode()).hexdigest()
    args=['auraconstruct','library','export','--db',str(db),'-o',str(out),'--exclude-sequence-sha256',digest,'--exclude-sequence-sha256',digest.upper()]
    monkeypatch.setattr(sys,'argv',args);main();data=json.loads(capsys.readouterr().out)
    assert data['selection']['excluded_records']==1 and data['selection']['excluded_sequence_sha256']==[digest] and len(data['metadata_revision'])==64
    original=out.read_bytes();monkeypatch.setattr(sys,'argv',args[:-1]+['bad'])
    with pytest.raises(SystemExit) as exc:main()
    assert exc.value.code==2 and out.read_bytes()==original
