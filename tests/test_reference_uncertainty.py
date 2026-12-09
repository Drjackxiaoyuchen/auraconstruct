from copy import deepcopy
import hashlib
import io
import json
import struct
from zipfile import ZipFile
from xml.etree import ElementTree as ET

import pytest
from Bio.Seq import Seq

from auraconstruct.annotate import exact_annotate,exact_annotate_records,EXACT_REFERENCE_POLICY
from auraconstruct.model import Construct,Feature
from auraconstruct.sequence_io import to_genbank,from_dict,UNKNOWN_STRANDS
from auraconstruct.server import create_app

PART='TTGCGTACCGTATGCAAGTC'


def reference(strand=1,strands=None):
    return Construct('ref','Reference',PART,'linear',[Feature('part','Part','CDS','cds',([[10,20],[0,10]] if strand==-1 else [[0,10],[10,20]]),strand,segment_strands=strands or [],qualifiers={'note':['source evidence']})],'source.json','json')


def target():
    return Construct('q','Query','CCCC'+PART+'GGGG','linear',[],'query.fa','fasta',['No annotations found. Use a reference.'])


@pytest.mark.parametrize('strand,strands,marker,reason',[
    (0,[],False,'unknown-or-mixed-strand'),
    (0,[1,-1],False,'unknown-or-mixed-strand'),
    (0,[-1,-1],False,'unknown-or-mixed-strand'),
    (1,[0,1],False,'inconsistent-segment-strands'),
    (-1,[-1,0],False,'inconsistent-segment-strands'),
    (1,[1,-1],False,'inconsistent-segment-strands'),
    (1,[1,1],True,'uncertainty-marker'),
])
def test_uncertain_reference_features_are_audited_without_direction_or_whole_record_fallback(strand,strands,marker,reason):
    ref=reference(strand,strands);c=target()
    if marker:ref.features[0].qualifiers[UNKNOWN_STRANDS]=['invalid marker']
    before=deepcopy((c.to_dict(),ref.to_dict()));out=exact_annotate_records(c,[ref],'source.json')
    assert not out.features and (c.to_dict(),ref.to_dict())==before
    assert any(w.startswith('No annotations found') for w in out.warnings)
    assert any('no direction was inferred' in w for w in out.warnings)
    review=out.provenance['reference_exclusion_reviews'][0];row=review['excluded_features'][0]
    assert review['policy']==EXACT_REFERENCE_POLICY and review['features_added']==0 and review['reference_sha256'] is None
    assert review['query_sequence_sha256']==hashlib.sha256(c.sequence.encode()).hexdigest()
    assert row['reason']==reason and row['segments']==ref.features[0].segments and row['strand']==strand
    assert row['segment_strands']==(strands or [strand]*2) and row['reference_sequence_sha256']==hashlib.sha256(PART.encode()).hexdigest()
    assert from_dict(json.loads(json.dumps(out.to_dict()))).to_dict()==out.to_dict()


@pytest.mark.parametrize('strand',[1,-1])
def test_known_consistent_joined_references_retain_both_query_orientations(strand):
    ref=reference(strand,[strand,strand]);c=target();out=exact_annotate_records(c,[ref],'source.json')
    assert len(out.features)==1 and out.features[0].strand==strand and out.features[0].segments==[[4,24]]
    assert out.sequence==c.sequence and not out.provenance and not any(w.startswith('No annotations found') for w in out.warnings)


def test_mixed_reference_file_adds_only_known_hits_and_keeps_raw_file_and_query_identities():
    known=reference();unknown=reference(0);unknown.name='Unknown';raw=to_genbank(unknown)+to_genbank(known)
    c=target();out=exact_annotate(c,raw,'parts.gb')
    assert len(out.features)==1 and out.features[0].strand==1
    review=out.provenance['reference_exclusion_reviews'][0]
    assert review['reference_sha256']==hashlib.sha256(raw).hexdigest() and len(review['excluded_features'])==1
    assert review['excluded_features'][0]['record_index']==1 and review['features_added']==1
    rerun=exact_annotate(out,raw,'parts.gb');assert len(rerun.features)==1 and len(rerun.provenance['reference_exclusion_reviews'])==2


def test_upload_api_and_project_pptx_exports_keep_exclusion_review_and_existing_query_evidence():
    c=target();c.features=[Feature('source','Imported','CDS','cds',[[4,24]],0,qualifiers={'note':['source annotation']})];before=deepcopy(c.features[0]);raw=to_genbank(reference(0));client=create_app().test_client();headers={'X-AuraConstruct':'1'}
    response=client.post('/api/annotate',data={'record':json.dumps(c.to_dict()),'reference':(io.BytesIO(raw),'unknown.gb')},content_type='multipart/form-data',headers=headers)
    assert response.status_code==200;out=from_dict(response.get_json()['record']);assert out.features==[before]
    for fmt in ('json','pptx'):
        response=client.post('/api/export/'+fmt,json={'record':out.to_dict()},headers=headers);assert response.status_code==200
        if fmt=='json':assert json.loads(response.data)['records'][0]['provenance']==out.provenance
        else:
            with ZipFile(io.BytesIO(response.data)) as z:
                notes=''.join(ET.fromstring(z.read('ppt/notesSlides/notesSlide1.xml')).itertext());assert EXACT_REFERENCE_POLICY in notes and 'excluded_features' in notes


def test_native_snapgene_known_reverse_feature_keeps_relative_orientation():
    def packet(tag,data):return bytes([tag])+struct.pack('>I',len(data))+data
    raw=packet(9,b'SnapGene'+struct.pack('>HHH',1,1,1))+packet(0,b'\x00'+PART.encode())+packet(10,b'<Features><Feature name="Reverse" type="CDS" directionality="2"><Segment range="1-20"/></Feature></Features>')
    out=exact_annotate(target(),raw,'source.dna');assert len(out.features)==1 and out.features[0].strand==-1 and not out.provenance


def test_featureless_fasta_keeps_existing_as_written_sequence_matching():
    out=exact_annotate(target(),('>Part\n'+PART+'\n').encode(),'source.fa')
    assert len(out.features)==1 and out.features[0].segments==[[4,24]] and not out.provenance


def test_invalid_saved_review_history_fails_without_overwriting_input_evidence():
    c=target();c.provenance['reference_exclusion_reviews']='unrecognized metadata';before=deepcopy(c.to_dict())
    with pytest.raises(ValueError,match='reviews must be a list'):exact_annotate_records(c,[reference(0)],'source.json')
    assert c.to_dict()==before


def test_native_genbank_mixed_join_without_application_marker_is_excluded():
    from Bio import SeqIO
    from Bio.SeqFeature import SeqFeature,SimpleLocation,CompoundLocation
    from Bio.SeqRecord import SeqRecord
    r=SeqRecord(Seq(PART),id='mixed',name='mixed',annotations={'molecule_type':'DNA'})
    r.features=[SeqFeature(CompoundLocation([SimpleLocation(0,10,strand=1),SimpleLocation(10,20,strand=-1)]),type='CDS')]
    handle=io.StringIO();SeqIO.write(r,handle,'genbank');raw=handle.getvalue().encode();assert UNKNOWN_STRANDS.encode() not in raw
    out=exact_annotate(target(),raw,'mixed.gb');assert not out.features
    assert out.provenance['reference_exclusion_reviews'][0]['excluded_features'][0]['reason']=='unknown-or-mixed-strand'
