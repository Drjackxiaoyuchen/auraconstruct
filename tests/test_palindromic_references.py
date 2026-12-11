from copy import deepcopy
import hashlib
import io
import json
from zipfile import ZipFile
from xml.etree import ElementTree as ET

import pytest
from Bio.Seq import Seq

from auraconstruct.model import Construct,Feature
from auraconstruct.annotate import exact_annotate,exact_annotate_records,EXACT_ORIENTATION_POLICY
from auraconstruct.sequence_io import read_bytes,to_genbank,from_dict
from auraconstruct import library
from auraconstruct.server import create_app

PAL='ATGCAATTGCAT'
NONPAL='TTGCGTACCGTATGCAAGTC'


def reference(strand=1):
    return Construct('ref','Ref',PAL,'linear',[Feature('p','Pal','CDS','cds',[[0,len(PAL)]],strand,qualifiers={'note':['synthetic source evidence']})],'ref.json','json')


def query(sequence=None,topology='linear'):
    return Construct('q','Synthetic query',sequence or 'CCCC'+PAL+'GGGGG',topology,[],'query.fa','fasta')


@pytest.mark.parametrize('reference_strand',[1,-1])
def test_both_declared_reference_strands_produce_one_unknown_orientation_hit(reference_strand):
    assert PAL==str(Seq(PAL).reverse_complement());ref=reference(reference_strand);c=query();before=deepcopy((c.to_dict(),ref.to_dict()))
    result=exact_annotate_records(c,[ref],'ref.json');assert len(result.features)==1
    f=result.features[0];assert f.strand==0 and f.segment_strands==[0] and f.segments==[[4,16]]
    assert f.qualifiers['note'][0]=='synthetic source evidence' and any('orientation is undetermined' in v for v in f.qualifiers['note'])
    review=result.provenance['reference_orientation_reviews'][0];hit=review['ambiguous_hits'][0]
    assert review['policy']==EXACT_ORIENTATION_POLICY and review['reference_sha256'] is None
    assert hit['reference_feature_id']=='p' and hit['reference_record_id']=='ref' and hit['reference_part_sha256']==hashlib.sha256(PAL.encode()).hexdigest()
    assert review['query_sequence_sha256']==hashlib.sha256(c.sequence.encode()).hexdigest() and (c.to_dict(),ref.to_dict())==before


def test_repeated_placements_stay_distinct_without_double_counting_or_shared_qualifiers():
    ref=reference();result=exact_annotate_records(query('CCCC'+PAL+'GGGGG'+PAL+'TTTT'),[ref],'ref.json')
    assert [f.segments for f in result.features]==[[[4,16]],[[21,33]]] and all(f.strand==0 for f in result.features)
    result.features[0].qualifiers['note'].append('edited copy')
    assert 'edited copy' not in result.features[1].qualifiers['note'] and ref.features[0].qualifiers['note']==['synthetic source evidence']


def test_circular_origin_uses_query_coordinate_order_with_unknown_segment_directions():
    c=query(PAL[6:]+'CCCCCCC'+PAL[:6],'circular');result=exact_annotate_records(c,[reference(-1)],'ref.json')
    assert len(result.features)==1;f=result.features[0]
    assert f.segments==[[13,19],[0,6]] and f.strand==0 and f.segment_strands==[0,0]
    restored=read_bytes(to_genbank(result),'saved.gb')[0]
    assert restored.sequence==c.sequence and restored.topology==c.topology and restored.features[0].segments==f.segments and restored.features[0].segment_strands==[0,0]


def test_featureless_fasta_records_raw_input_checksum_without_inventing_feature_identity():
    raw=('>Pal\n'+PAL+'\n').encode();result=exact_annotate(query(),raw,'parts.fa');assert len(result.features)==1 and result.features[0].strand==0
    review=result.provenance['reference_orientation_reviews'][0]
    assert review['reference_sha256']==hashlib.sha256(raw).hexdigest() and review['ambiguous_hits'][0]['reference_feature_id'] is None


@pytest.mark.parametrize('strand',[1,-1])
def test_nonpalindromic_matching_keeps_previous_orientation_and_no_ambiguity_review(strand):
    sequence=NONPAL if strand==1 else str(Seq(NONPAL).reverse_complement())
    result=exact_annotate(query('CCCC'+sequence+'GGGG'),('>Part\n'+NONPAL).encode(),'ref.fa')
    assert len(result.features)==1 and result.features[0].strand==strand and result.features[0].segment_strands==[]
    assert 'reference_orientation_reviews' not in result.provenance


@pytest.mark.parametrize('source,strand',[('imported',1),('exact-reference:legacy.fa',-1)])
def test_saved_directional_annotations_are_retained_and_reruns_do_not_duplicate_new_unknown_hit(source,strand):
    c=query();c.features=[Feature('saved','Pal','CDS','cds',[[4,16]],strand,source=source,qualifiers={'note':['saved evidence']})];original=deepcopy(c.to_dict());saved=deepcopy(c.features[0]);raw=to_genbank(reference())
    result=exact_annotate(c,raw,'ref.gb');assert len(result.features)==2 and result.features[0]==saved and result.features[1].strand==0
    again=exact_annotate(result,raw,'ref.gb');assert again.features==result.features and again.provenance==result.provenance
    assert c.to_dict()==original


def test_existing_unknown_annotation_keeps_current_deduplication_without_rewriting_evidence():
    c=query();c.features=[Feature('saved','Pal','CDS','cds',[[4,16]],0,qualifiers={'note':['source evidence']})]
    result=exact_annotate(c,to_genbank(reference()),'ref.gb')
    assert result.features==c.features and 'reference_orientation_reviews' not in result.provenance


def test_api_exports_preserve_unknown_strand_review_and_editable_shapes():
    c=query();raw=to_genbank(reference());client=create_app().test_client();headers={'X-AuraConstruct':'1'}
    response=client.post('/api/annotate',data={'record':json.dumps(c.to_dict()),'reference':(io.BytesIO(raw),'ref.gb')},headers=headers,content_type='multipart/form-data');assert response.status_code==200
    result=from_dict(response.get_json()['record']);assert result.features[0].strand==0
    for fmt in ('json','gb','pptx'):
        response=client.post('/api/export/'+fmt,json={'record':result.to_dict()},headers=headers);assert response.status_code==200
        if fmt=='json':assert json.loads(response.data)['records'][0]['provenance']==result.provenance
        elif fmt=='gb':assert read_bytes(response.data,'saved.gb')[0].features[0].strand==0
        else:
            with ZipFile(io.BytesIO(response.data)) as z:
                notes=''.join(ET.fromstring(z.read('ppt/notesSlides/notesSlide1.xml')).itertext());assert EXACT_ORIENTATION_POLICY in notes and 'orientation is undetermined' in notes
                assert len(ET.fromstring(z.read('ppt/slides/slide1.xml')).findall('.//{http://schemas.openxmlformats.org/presentationml/2006/main}grpSp'))==1


def test_private_library_matches_remain_unknown_and_derived_evidence_is_not_promoted(tmp_path):
    db=tmp_path/'source/library.db';library.ingest(to_genbank(reference()),'ref.gb',source_url='https://example.org/synthetic',license_notice='synthetic fixture',path=db)
    result=library.annotate_library(query(),db);assert len(result.features)==1 and result.features[0].strand==0
    assert result.provenance['reference_orientation_reviews'][0]['reference_sha256'] is None and result.provenance['local_library_revision']
    derived=tmp_path/'derived/library.db';library.ingest(to_genbank(result),'derived.gb',source_url='https://example.org/derived',license_notice='synthetic fixture',path=derived)
    assert library.stats(derived)['observations']==1 and library.stats(derived)['matchable_parts']==0 and library.stats(db)['observations']==1


def test_unrecognized_orientation_history_is_rejected_without_overwriting_inputs():
    c=query();c.provenance['reference_orientation_reviews']='unrecognized';before=deepcopy(c.to_dict())
    with pytest.raises(ValueError,match='orientation reviews must be a list'):exact_annotate_records(c,[reference()],'ref.json')
    assert c.to_dict()==before


@pytest.mark.parametrize('sequence',['ACGTACGT','ACGTNNNNACGT'])
def test_short_or_ambiguous_palindromic_references_stay_excluded(sequence):
    result=exact_annotate(query('CCCC'+sequence+'GGGG'),('>Pal\n'+sequence).encode(),'ref.fa')
    assert not result.features and 'reference_orientation_reviews' not in result.provenance


@pytest.mark.parametrize('label',['Pal','Strand undetermined'])
def test_unknown_direction_markers_stay_readable_and_do_not_replace_feature_group_names(label):
    from auraconstruct.scene import build_pages,W,H
    from auraconstruct.pptx import to_pptx
    ref=reference();ref.features[0].label=label
    c=exact_annotate(query(),to_genbank(ref),'ref.gb');pages=build_pages(c)
    markers=[i for i in pages[0].items if i.kind=='text' and i.text=='?' and i.group==c.features[0].id]
    assert len(markers)==1 and markers[0].size>=12
    assert markers[0].x>=0 and markers[0].y>=0 and markers[0].x+markers[0].w<=W and markers[0].y+markers[0].h<=H
    with ZipFile(io.BytesIO(to_pptx(pages))) as z:
        P='http://schemas.openxmlformats.org/presentationml/2006/main';groups=ET.fromstring(z.read('ppt/slides/slide1.xml')).findall('.//{'+P+'}grpSp')
        assert len(groups)==1 and groups[0].find('{'+P+'}nvGrpSpPr/{'+P+'}cNvPr').attrib['name'].endswith(' / '+label)
