"""Equal coordinates and labels do not make different GenBank feature types equivalent."""
from copy import deepcopy
import hashlib
import io
import json
from zipfile import ZipFile
from xml.etree import ElementTree as ET

import pytest
from Bio.Seq import Seq

from auraconstruct.annotate import exact_annotate,exact_annotate_records,EXACT_TYPE_POLICY
from auraconstruct.model import Construct,Feature
from auraconstruct.sequence_io import read_bytes,to_genbank,from_dict
from auraconstruct.server import create_app

DNA='TTGCGTACCGTATGCAAGTC'


def reference(order=('gene','CDS')):
    return Construct('r','Reference',DNA,'linear',[
        Feature('r'+str(i), 'part',kind,'cds' if kind=='CDS' else 'generic',[[0,len(DNA)]],1,
                qualifiers={'note':[kind+' source evidence'],'product':[kind+' assertion']})
        for i,kind in enumerate(order)],'ref.json','json')


@pytest.mark.parametrize('order',[('gene','CDS'),('CDS','gene')])
@pytest.mark.parametrize('strand',[1,-1])
@pytest.mark.parametrize('circular',[False,True])
def test_distinct_source_types_keep_qualifiers_orientation_and_order_on_linear_and_origin_hits(order,strand,circular):
    seq=DNA if strand==1 else str(Seq(DNA).reverse_complement())
    sequence=seq[8:]+'CCCC'+seq[:8] if circular else 'CCCC'+seq+'GGGG'
    query=Construct('q','q',sequence,'circular' if circular else 'linear',[],'query.fa','fasta')
    ref=reference(order);before=deepcopy((ref.to_dict(),query.to_dict()));out=exact_annotate_records(query,[ref],'reference.json')
    assert (ref.to_dict(),query.to_dict())==before and [f.type for f in out.features]==list(order)
    assert all(f.strand==strand for f in out.features) and out.features[0].segments==out.features[1].segments
    for f in out.features:assert f.qualifiers['product']==[f.type+' assertion'] and f.qualifiers['note'][0]==f.type+' source evidence'
    review=out.provenance['reference_type_reviews'][0];group=review['coincident_type_groups'][0]
    assert review['policy']==EXACT_TYPE_POLICY and review['reference_sha256'] is None and review['query_topology']==query.topology
    assert review['query_sequence_sha256']==hashlib.sha256(query.sequence.encode()).hexdigest()
    assert group['segments']==out.features[0].segments and group['strand']==strand and len(group['features'])==len(group['new_matches'])==2
    assert [m['reference_feature_id'] for m in group['new_matches']]==['r0','r1']
    assert all(m['reference_sequence_sha256']==hashlib.sha256(DNA.encode()).hexdigest() for m in group['new_matches'])
    assert from_dict(json.loads(json.dumps(out.to_dict()))).to_dict()==out.to_dict()
    again=exact_annotate_records(out,[ref],'reference.json');assert again.features==out.features and again.provenance==out.provenance


@pytest.mark.parametrize('kind',['gene','CDS'])
def test_existing_query_evidence_is_unchanged_and_only_the_other_type_is_added(kind):
    c=Construct('q','q',DNA,'linear',[Feature('saved','part',kind,'generic',[[0,20]],1,qualifiers={'note':['original query evidence']})],'saved.gb','genbank')
    before=deepcopy(c.to_dict());raw=to_genbank(reference());out=exact_annotate(c,raw,'ref.gb')
    assert c.to_dict()==before and out.features[0]==c.features[0] and len(out.features)==2
    review=out.provenance['reference_type_reviews'][0];group=review['coincident_type_groups'][0]
    assert review['reference_sha256']==hashlib.sha256(raw).hexdigest() and len(group['new_matches'])==1
    assert {f.type for f in out.features}=={'gene','CDS'} and group['features'][0]['source']=='imported'


def test_same_type_duplicates_and_different_labels_keep_prior_behavior_without_type_review():
    ref=reference(('CDS','CDS'));out=exact_annotate_records(Construct('q','q',DNA,'linear',[],'q.fa','fasta'),[ref],'r.json')
    assert len(out.features)==1 and 'reference_type_reviews' not in out.provenance
    ref.features[1].label='alias';out=exact_annotate_records(Construct('q','q',DNA,'linear',[],'q.fa','fasta'),[ref],'r.json')
    assert len(out.features)==2 and 'reference_type_reviews' not in out.provenance


def test_new_type_gets_unique_id_when_saved_query_has_sparse_generated_ids():
    c=Construct('q','q',DNA,'linear',[Feature('exact-2','part','gene','generic',[[0,20]],1)],'saved.json','json')
    before=deepcopy(c.features);out=exact_annotate_records(c,[reference()],'ref.json')
    assert out.features[0]==before[0] and [f.id for f in out.features]==['exact-2','exact-3']
    group=out.provenance['reference_type_reviews'][0]['coincident_type_groups'][0]
    assert group['new_matches'][0]['feature_id']=='exact-3' and group['features'][0]['feature_id']=='exact-2'


def test_multiple_placements_and_reference_records_are_grouped_once_each_without_merging_observations():
    ref=reference(('gene',));other=reference(('CDS',));other.id='second';third=reference(('promoter',));third.id='third'
    query=Construct('q','q',DNA+'CCCC'+DNA,'linear',[],'q.fa','fasta')
    out=exact_annotate_records(query,[ref,other,third],'multi.json');assert len(out.features)==6
    groups=out.provenance['reference_type_reviews'][0]['coincident_type_groups'];assert len(groups)==2
    assert all(len(g['features'])==3 and [m['reference_record_index'] for m in g['new_matches']]==[1,2,3] for g in groups)


def test_api_and_genbank_project_native_pptx_keep_both_types_and_review():
    query=Construct('q','q',DNA,'linear',[],'q.fa','fasta');raw=to_genbank(reference());client=create_app().test_client();headers={'X-AuraConstruct':'1'}
    response=client.post('/api/annotate',data={'record':json.dumps(query.to_dict()),'reference':(io.BytesIO(raw),'ref.gb')},content_type='multipart/form-data',headers=headers)
    assert response.status_code==200;out=response.get_json()['record'];assert [f['type'] for f in out['features']]==['gene','CDS']
    for fmt in ('gb','json','pptx'):
        response=client.post('/api/export/'+fmt,json={'record':out},headers=headers);assert response.status_code==200
        if fmt=='gb':
            c=read_bytes(response.data,'saved.gb')[0];assert [f.type for f in c.features]==['gene','CDS'] and c.sequence==DNA
        elif fmt=='json':assert json.loads(response.data)['records'][0]['provenance']==out['provenance']
        else:
            with ZipFile(io.BytesIO(response.data)) as z:
                root=ET.fromstring(z.read('ppt/slides/slide1.xml'));groups=root.findall('.//{http://schemas.openxmlformats.org/presentationml/2006/main}grpSp');assert len(groups)==2
                notes=''.join(ET.fromstring(z.read('ppt/notesSlides/notesSlide1.xml')).itertext());assert EXACT_TYPE_POLICY in notes and 'coincident_type_groups' in notes


def test_invalid_type_review_history_fails_without_rewriting_query_or_reference():
    c=Construct('q','q',DNA,'linear',[],'q.fa','fasta');c.provenance['reference_type_reviews']='unknown saved metadata';ref=reference();before=deepcopy((c.to_dict(),ref.to_dict()))
    with pytest.raises(ValueError,match='type reviews must be a list'):exact_annotate_records(c,[ref],'r.json')
    assert (c.to_dict(),ref.to_dict())==before


def test_palindromic_types_share_unknown_orientation_without_collapsing_semantics():
    pal='ATGCGTACGCAT';ref=reference();ref.sequence=pal
    for f in ref.features:f.segments=[[0,len(pal)]]
    out=exact_annotate_records(Construct('q','q',pal,'linear',[],'q.fa','fasta'),[ref],'ref.json')
    assert len(out.features)==2 and all(f.strand==0 for f in out.features)
    assert len(out.provenance['reference_orientation_reviews'][0]['ambiguous_hits'])==2
    assert len(out.provenance['reference_type_reviews'][0]['coincident_type_groups'])==1
