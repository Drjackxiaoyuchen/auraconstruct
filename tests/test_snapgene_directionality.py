from copy import deepcopy
import base64
import gzip
import hashlib
import io
import json
import struct
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import pytest
from Bio import SeqIO

from auraconstruct import library
from auraconstruct.annotate import exact_annotate
from auraconstruct.model import Construct
from auraconstruct.sequence_io import read_bytes,to_genbank,from_dict
from auraconstruct.server import create_app
from auraconstruct.snapgene import NATIVE_QUALIFIER,POLICY

DNA='TTGCGTACCGTATGCAAGTC'+'ACGT'*95

def packet(tag,data):return bytes([tag])+len(data).to_bytes(4,'big')+data

def feature(direction='0',segments='<Segment range="1-20"/>',qualifiers='',name='Feature',kind='CDS'):
    attribute='' if direction is None else f' directionality="{direction}"'
    return f'<Feature name="{name}" type="{kind}"{attribute}>{segments}{qualifiers}</Feature>'

def native(features,extra=(),circular=True):
    return packet(9,b'SnapGene'+struct.pack('>HHH',1,1,1))+packet(0,bytes([int(circular)])+DNA.encode())+b''.join(extra)+packet(10,('<Features>'+features+'</Features>').encode())

def tag(f):return json.loads(base64.b64decode(''.join(f.qualifiers[NATIVE_QUALIFIER][-1].split())))

def geometry(c):return [(f.type,f.segments,f.strand,f.segment_strands) for f in c.features]


@pytest.mark.parametrize('direction',['0',None,'3','9'])
def test_non_single_native_directions_are_retained_without_becoming_forward(direction):
    raw=native(feature(direction));before=bytes(raw);legacy=SeqIO.read(io.BytesIO(raw),'snapgene');assert legacy.features[0].location.strand==1
    c=read_bytes(raw,'source.dna')[0];f=c.features[0]
    assert f.strand==0 and f.segment_strands==[0] and f.segments==[[0,20]]
    assert c.sequence==DNA and c.topology=='circular' and raw==before
    assert tag(f)=={'v':1,'feature_index':1,'raw_sha256':hashlib.sha256(raw).hexdigest(),'directionality':direction}
    assert c.provenance['snapgene_import']=={'policy':POLICY,'raw_sha256':hashlib.sha256(raw).hexdigest(),'features_in_native_packets':1,'unknown_strand_features':1}
    assert any('model strands are unknown' in w for w in c.warnings)
    assert geometry(read_bytes(to_genbank(c),'saved.gb')[0])==geometry(c)
    assert from_dict(json.loads(json.dumps(c.to_dict()))).to_dict()==c.to_dict()


@pytest.mark.parametrize('direction,strand',[('1',1),('2',-1)])
def test_explicit_native_directions_preserve_complex_ordered_locations_and_source_qualifiers(direction,strand):
    segments='<Segment range="1-10" name="first"/><Segment range="11-20" type="gap"/><Segment range="21-30" name="second"/>'
    raw=native(feature(direction,segments,'<Q name="note"><V text="source &amp; evidence"/></Q>'))
    baseline=SeqIO.read(io.BytesIO(raw),'snapgene');c=read_bytes(raw,'source.dna')[0];f=c.features[0]
    assert f.strand==strand and f.segments==[[int(p.start),int(p.end)] for p in baseline.features[0].location.parts]
    assert f.segment_strands==[strand,strand] and c.provenance['snapgene_import']['unknown_strand_features']==0
    for k,v in baseline.features[0].qualifiers.items():assert f.qualifiers[k]==v


def test_circular_origin_unknowns_and_gzip_hash_retain_native_coordinate_order():
    raw=native(feature('0','<Segment range="391-10"/>'));c=read_bytes(gzip.compress(raw),'source.dna.gz')[0]
    assert c.features[0].segments==[[390,400],[0,10]] and c.features[0].segment_strands==[0,0]
    assert c.provenance['snapgene_import']['raw_sha256']==hashlib.sha256(raw).hexdigest()
    assert geometry(read_bytes(to_genbank(c),'again.gb')[0])==geometry(c)


def test_duplicate_labels_locations_and_interleaved_primers_keep_feature_identity():
    primers=packet(5,b'<Primers><Primer name="Same"><BindingSite location="0-19" boundStrand="0"/></Primer></Primers>')
    raw=native(feature('0',name='Same',kind='primer_bind')+feature('1',name='Same',kind='primer_bind'),extra=[primers])
    c=read_bytes(raw,'source.dna')[0];assert len(c.features)==3
    assert [f.segments for f in c.features]==[[[0,20]]]*3
    assert [f.strand for f in c.features]==[1,0,1] and NATIVE_QUALIFIER not in c.features[0].qualifiers
    assert [tag(f)['feature_index'] for f in c.features[1:]]==[1,2]


def test_multiple_feature_packets_keep_native_entry_ordinals():
    extra=packet(10,('<Features>'+feature('0',name='Same')+'</Features>').encode())
    raw=native(feature('2',name='Same'),extra=[extra]);c=read_bytes(raw,'source.dna')[0]
    assert [f.strand for f in c.features]==[0,-1] and [tag(f)['feature_index'] for f in c.features]==[1,2]


def test_existing_owned_and_internal_looking_source_qualifiers_are_preserved():
    q='<Q name="ac_snapgene_native"><V text="existing source metadata"/></Q><Q name="_ac_sg_native"><V text="source value"/></Q><Q name="note"><V text="β &amp; source&#10;line"/></Q>'
    raw=native(feature('0',qualifiers=q));baseline=SeqIO.read(io.BytesIO(raw),'snapgene');original=deepcopy(baseline.features[0].qualifiers)
    c=read_bytes(raw,'source.dna')[0];f=c.features[0]
    for key,value in original.items():assert f.qualifiers[key][:len(value)]==value
    assert len(f.qualifiers[NATIVE_QUALIFIER])==2 and tag(f)['directionality']=='0'
    assert '_ac_sg_native_' not in f.qualifiers


def test_native_display_metadata_controls_import_without_reusing_copied_genbank_transport():
    unknown=read_bytes(native(feature('0')),'source.dna')[0]
    transport=SeqIO.read(io.StringIO(to_genbank(unknown).decode()),'genbank').features[0].qualifiers['ac_unknown_strands'][0]
    raw=native(feature('1',qualifiers='<Q name="ac_unknown_strands"><V text="'+transport+'"/></Q>'))
    c=read_bytes(raw,'source.dna')[0]
    assert c.features[0].strand==1 and c.features[0].qualifiers['ac_unknown_strands']==[transport]
    assert any('native SnapGene directionality controls' in w for w in c.warnings)


def test_nondirectional_native_references_are_excluded_by_both_reference_routes(tmp_path):
    raw=native(feature('0'));q=Construct('q','Query',DNA,'circular',[],'query.fa','fasta')
    result=exact_annotate(q,raw,'source.dna');assert not result.features and result.provenance['reference_exclusion_reviews'][0]['excluded_features'][0]['strand']==0
    db=tmp_path/'library.db';out=library.ingest(raw,'source.dna',source_url='https://example.org/synthetic',license_notice='synthetic test fixture',path=db)
    assert out['total']['observations']==1 and out['total']['matchable_parts']==0
    assert (tmp_path/'raw'/(out['source_sha256']+'.bin')).read_bytes()==raw


def test_import_api_sniffs_native_cookie_and_exports_audit_and_editable_powerpoint():
    raw=native(feature('0'));client=create_app().test_client();headers={'X-AuraConstruct':'1'}
    response=client.post('/api/import',data={'files':(io.BytesIO(raw),'renamed.bin')},content_type='multipart/form-data',headers=headers)
    assert response.status_code==200;c=from_dict(response.get_json()['records'][0]);assert c.source_format=='snapgene' and c.features[0].strand==0
    for fmt in ('json','gb','pptx'):
        response=client.post('/api/export/'+fmt,json={'record':c.to_dict()},headers=headers);assert response.status_code==200
        if fmt=='json':assert json.loads(response.data)['records'][0]['provenance']==c.provenance
        elif fmt=='gb':assert read_bytes(response.data,'out.gb')[0].features[0].strand==0
        else:
            with ZipFile(io.BytesIO(response.data)) as z:
                notes=''.join(ET.fromstring(z.read('ppt/notesSlides/notesSlide1.xml')).itertext());assert POLICY in notes and NATIVE_QUALIFIER in notes
                assert len(ET.fromstring(z.read('ppt/slides/slide1.xml')).findall('.//{http://schemas.openxmlformats.org/presentationml/2006/main}grpSp'))==1


@pytest.mark.parametrize('suffix',[b'\x0a',b'\x0a\x00\x00\x00\x10short',packet(10,b'<Features>')])
def test_malformed_packets_or_xml_fail_clearly_without_partial_models(suffix):
    raw=packet(9,b'SnapGene'+struct.pack('>HHH',1,1,1))+packet(0,b'\x01'+DNA.encode())+suffix
    with pytest.raises(ValueError):read_bytes(raw,'bad.dna')


@pytest.mark.parametrize('change',['missing','duplicate'])
def test_changed_parser_feature_association_fails_without_fallback_guessing(monkeypatch,change):
    original_parse=SeqIO.parse
    def changed_parse(*args,**kwargs):
        for record in original_parse(*args,**kwargs):
            if change=='missing':record.features[0].qualifiers.clear()
            else:record.features.append(deepcopy(record.features[0]))
            yield record
    monkeypatch.setattr(SeqIO,'parse',changed_parse)
    with pytest.raises(ValueError,match='associate native'):read_bytes(native(feature('0')),'source.dna')
