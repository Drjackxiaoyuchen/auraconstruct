from copy import deepcopy
import hashlib
import io
import json
import sqlite3

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature,SimpleLocation
from Bio.SeqRecord import SeqRecord

from auraconstruct.model import Construct,Feature
from auraconstruct.sequence_io import read_bytes,to_genbank,from_dict
from auraconstruct import library

DIGEST=hashlib.sha256(b'synthetic database identity claim').hexdigest()


def record_bytes(values,other=None,fmt='genbank'):
    r=SeqRecord(Seq('ACGT'*100),id='fixture',name='fixture',annotations={'molecule_type':'DNA','topology':'circular'})
    r.features=[SeqFeature(SimpleLocation(20,80,strand=-1),type='CDS',qualifiers={'label':['Feature'],'ac_db_fingerprint':values,**(other or {})})]
    out=io.StringIO();SeqIO.write(r,out,fmt);return out.getvalue().encode()


@pytest.mark.parametrize('digest',[DIGEST,DIGEST.upper()])
def test_wrapped_engine_fingerprint_is_restored_as_a_claim_with_original_parsed_value(digest):
    raw=record_bytes([digest]);parsed=SeqIO.read(io.StringIO(raw.decode()),'genbank')
    original=parsed.features[0].qualifiers['ac_db_fingerprint'][0];assert original!=digest
    c=read_bytes(raw,'legacy.gb')[0]
    assert c.features[0].qualifiers['ac_db_fingerprint']==[digest]
    assert c.provenance['import_repairs']==[{'kind':'genbank-checksum-wrapping-v1','feature_index':1,'qualifier':'ac_db_fingerprint','parsed_value':original,'restored_value':digest}]
    assert any('does not verify the database' in w for w in c.warnings)
    assert c.sequence==str(parsed.seq) and c.topology=='circular'
    assert c.features[0].segments==[[20,80]] and c.features[0].strand==-1
    assert from_dict(json.loads(json.dumps(c.to_dict()))).to_dict()==c.to_dict()
    saved=deepcopy(c.to_dict());again=read_bytes(to_genbank(c),'again.gb')[0]
    assert again.features[0].qualifiers['ac_db_fingerprint']==[digest] and c.to_dict()==saved


@pytest.mark.parametrize('values',[
    [],[''],['not a digest'],['a'*63],['g'*64],['a'*65],
    [DIGEST,DIGEST],[DIGEST[:30]+'\u00a0'+DIGEST[30:]],
])
def test_invalid_or_ambiguous_claims_are_retained_without_repairs(values):
    raw=record_bytes(values);native=SeqIO.read(io.StringIO(raw.decode()),'genbank')
    c=read_bytes(raw,'input.gb')[0]
    assert c.features[0].qualifiers.get('ac_db_fingerprint')==native.features[0].qualifiers.get('ac_db_fingerprint')
    assert 'import_repairs' not in c.provenance and not any('Restored whitespace' in w for w in c.warnings)


def test_arbitrary_source_qualifiers_and_other_checksum_fields_are_not_normalized():
    q={'note':[DIGEST],'db_xref':['SomeDB:'+DIGEST],'library_part_sha256':[DIGEST],'custom_checksum':[DIGEST]}
    raw=record_bytes([DIGEST],q);native=SeqIO.read(io.StringIO(raw.decode()),'genbank');c=read_bytes(raw,'input.gb')[0]
    for key in q:assert c.features[0].qualifiers[key]==native.features[0].qualifiers[key]
    assert all(repair['qualifier']=='ac_db_fingerprint' for repair in c.provenance['import_repairs'])


def test_no_repair_for_already_unwrapped_values_or_other_formats():
    r=SeqIO.read(io.StringIO(record_bytes([DIGEST]).decode()),'genbank');r.features[0].qualifiers['ac_db_fingerprint']=[DIGEST]
    from auraconstruct.sequence_io import from_record
    c=from_record(r,'already.gb','genbank');assert c.features[0].qualifiers['ac_db_fingerprint']==[DIGEST] and not c.provenance
    raw=record_bytes([DIGEST],fmt='embl');native=SeqIO.read(io.StringIO(raw.decode()),'embl')
    c=read_bytes(raw,'input.embl')[0];assert c.features[0].qualifiers['ac_db_fingerprint']==native.features[0].qualifiers['ac_db_fingerprint'] and not c.provenance


def test_unknown_strand_transport_still_restores_uncertainty_and_repair_audit_coexists():
    c=Construct('fixture','fixture','ACGT'*100,'circular',[Feature('f','Feature','CDS','cds',[[370,400],[0,20]],0,segment_strands=[0,0],qualifiers={'ac_db_fingerprint':[DIGEST]})],'test.json','json')
    restored=read_bytes(to_genbank(c),'saved.gb')[0];f=restored.features[0]
    assert f.strand==0 and f.segment_strands==[0,0] and f.segments==c.features[0].segments
    assert f.qualifiers['ac_db_fingerprint']==[DIGEST] and len(restored.provenance['import_repairs'])==1


def test_checksum_repair_does_not_turn_predictions_into_source_library_evidence(tmp_path):
    raw=record_bytes([DIGEST]);db=tmp_path/'library.db';result=library.ingest(raw,'predicted.gb',source_url='https://example.org/prediction',license_notice='synthetic fixture',path=db)
    assert result['added']['observations']==1 and result['total']['matchable_parts']==0
    with sqlite3.connect(db) as con:
        qualifiers,evidence=con.execute('SELECT qualifiers,evidence FROM observations').fetchone()
        assert json.loads(qualifiers)['ac_db_fingerprint']==[DIGEST] and evidence=='predicted'
        assert (tmp_path/'raw'/(result['source_sha256']+'.bin')).read_bytes()==raw


def test_repair_audit_uses_original_feature_index_and_does_not_mutate_parsed_source():
    from auraconstruct.sequence_io import from_record
    r=SeqIO.read(io.StringIO(record_bytes([DIGEST]).decode()),'genbank')
    r.features.insert(0,SeqFeature(SimpleLocation(0,len(r)),type='source',qualifiers={'note':['source context']}))
    original=deepcopy(r.features[1].qualifiers)
    c=from_record(r,'input.gb','genbank')
    assert len(c.features)==1 and c.provenance['import_repairs'][0]['feature_index']==2
    assert r.features[1].qualifiers==original and c.features[0].qualifiers['ac_db_fingerprint']==[DIGEST]
