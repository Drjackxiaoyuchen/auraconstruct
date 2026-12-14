"""Readable review coordinates preserve strand/boundary uncertainty and source data."""
from copy import deepcopy
import struct

import pytest

from auraconstruct.feature_review import feature_review
from auraconstruct.model import Construct,Feature
from auraconstruct.sequence_io import read_bytes,to_genbank,FUZZY_BOUNDS,UNKNOWN_STRANDS
from auraconstruct.server import create_app


def construct(strand=1,segments=None,strands=None,fuzzy=False,qualifiers=None):
    return Construct('c','Review fixture','ACGT'*25,'circular',[
        Feature('f','Feature','CDS','cds',segments or [[0,10]],strand,
                segment_strands=strands or [],fuzzy=fuzzy,qualifiers=qualifiers or {})],'fixture.json','json')


@pytest.mark.parametrize('strand',[-1,0,1])
def test_recorded_orientation_and_display_bounds_do_not_validate_biology(strand):
    c=construct(strand);before=deepcopy(c.to_dict());r=feature_review(c,'f');loc=r['location']
    assert loc['strand']==strand and loc['segments'][0]['strand']==strand
    assert loc['segments'][0]['start']==1 and loc['segments'][0]['end']==10
    assert loc['model_segments']==[[0,10]] and loc['all_strands_known_and_consistent']==(strand!=0)
    assert 'unverified' in loc['boundary_status'] and loc['metadata_notes']==[]
    loc['model_segments'][0][0]=4;loc['segments'][0]['end']=50
    assert c.to_dict()==before


@pytest.mark.parametrize('strand,strands,known',[
    (-1,[-1,-1],True),(0,[0,0],False),(0,[1,-1],False),
    (1,[0,1],False),(0,[1,1],False),(-1,[1,-1],False),
])
def test_ordered_origin_segments_keep_individual_strands_and_unknown_aggregate(strand,strands,known):
    c=construct(strand,[[90,100],[0,10]],strands);loc=feature_review(c,'f')['location']
    assert [(s['start'],s['end'],s['strand']) for s in loc['segments']]==[(91,100,strands[0]),(1,10,strands[1])]
    assert loc['model_segments']==[[90,100],[0,10]] and loc['strand']==strand and loc['all_strands_known_and_consistent'] is known


@pytest.mark.parametrize('marker',[FUZZY_BOUNDS,UNKNOWN_STRANDS])
@pytest.mark.parametrize('value',[[],['invalid metadata'],['unsupported','conflicting']])
def test_presence_of_unvalidated_metadata_is_disclosed_without_claiming_validity(marker,value):
    c=construct(qualifiers={marker:value});before=deepcopy(c.to_dict());r=feature_review(c,'f');loc=r['location']
    assert loc['strand']==1 and loc['fuzzy'] is False and len(loc['metadata_notes'])==1
    assert 'presence alone does not validate' in loc['metadata_notes'][0]
    if marker==FUZZY_BOUNDS:assert 'requires review' in loc['boundary_status']
    assert r['qualifiers'][marker]==value and c.to_dict()==before


def test_fuzzy_unknown_flags_and_wrapped_genbank_markers_remain_readable_without_endpoint_inference():
    c=construct(0,[[90,100],[0,10]],[0,0],True)
    restored=read_bytes(to_genbank(c),'saved.gb')[0];r=feature_review(restored,restored.features[0].id);loc=r['location']
    assert loc['fuzzy'] is True and loc['strand']==0 and 'integer bounds' in loc['boundary_status']
    assert len(loc['metadata_notes'])==2 and [(s['start'],s['end']) for s in loc['segments']]==[(91,100),(1,10)]
    assert all(s['strand_label']=='Unknown (0)' for s in loc['segments'])


def test_native_snapgene_unsupported_direction_is_reviewed_as_unknown_without_decoding_source_claims():
    def packet(tag,payload):return bytes([tag])+struct.pack('>I',len(payload))+payload
    raw=packet(9,b'SnapGene'+struct.pack('>HHH',1,1,1))+packet(0,b'\x00'+b'ACGT'*25)+packet(10,b'<Features><Feature name="Native" type="CDS" directionality="0"><Segment range="1-10"/></Feature></Features>')
    c=read_bytes(raw,'native.dna')[0];r=feature_review(c,c.features[0].id)
    assert r['location']['strand']==0 and r['location']['segments'][0]['strand']==0 and 'ac_snapgene_native' in r['qualifiers']


def test_api_keeps_readonly_location_evidence_and_literal_untrusted_labels_and_notes():
    c=construct(0,[[90,100],[0,10]],[0,-1],True,{FUZZY_BOUNDS:['<script>malformed</script>']});c.features[0].label='<img src=x onerror=alert(1)>';before=deepcopy(c.to_dict())
    response=create_app().test_client().post('/api/feature-review',json={'record':before,'feature_id':'f'},headers={'X-AuraConstruct':'1'})
    assert response.status_code==200;data=response.get_json()
    assert data['label']==c.features[0].label and data['qualifiers'][FUZZY_BOUNDS]==['<script>malformed</script>']
    assert data['location']['fuzzy'] and data['location']['segments'][1]['strand']==-1 and c.to_dict()==before
