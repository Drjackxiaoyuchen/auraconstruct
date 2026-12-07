from copy import deepcopy
import base64
import io
import json
import sqlite3

import pytest
from Bio import SeqIO
from Bio.SeqFeature import SimpleLocation

from auraconstruct.model import Construct,Feature
from auraconstruct.sequence_io import read_bytes,to_genbank,UNKNOWN_STRANDS
from auraconstruct import library


def example(strand=0,segments=None,strands=None):
    return Construct('c','Unknown strand fixture','ACGT'*100,'circular',[
        Feature('f','Original feature','CDS','cds',segments or [[20,60]],strand,
                segment_strands=strands or [],qualifiers={'note':['original evidence']})
    ],'input.json','json')


def effective(c):
    f=c.features[0];return f.strand,f.segments,f.segment_strands or [f.strand]*len(f.segments)


@pytest.mark.parametrize('strand,segments,strands',[
    (0,[[20,60]],[]),
    (0,[[370,400],[0,20]],[0,0]),
    (0,[[20,40],[100,130]],[1,-1]),
    (0,[[20,40],[100,130]],[0,-1]),
    (0,[[20,40],[100,130]],[-1,0]),
    (1,[[20,40],[100,130]],[0,1]),
    (0,[[20,60]],[-1]),
])
def test_unknown_feature_and_segment_strands_roundtrip_without_mutating_input(strand,segments,strands):
    c=example(strand,segments,strands);before=deepcopy(c.to_dict())
    restored=read_bytes(to_genbank(c),'saved.gb')[0]
    assert c.to_dict()==before and effective(restored)==effective(c)
    assert restored.sequence==c.sequence and restored.topology==c.topology
    assert restored.features[0].qualifiers['note']==['original evidence']
    assert not any('Ignored ac_unknown_strands' in w for w in restored.warnings)
    again=read_bytes(to_genbank(restored),'again.gb')[0];assert effective(again)==effective(c)


def test_wrapped_metadata_supports_long_joins_and_can_be_removed_by_known_strand_edit():
    c=example(0,[[i,i+3] for i in range(0,300,10)],[0]*30)
    raw=to_genbank(c);restored=read_bytes(raw,'saved.gb')[0];assert effective(restored)==effective(c)
    assert any(ch.isspace() for ch in restored.features[0].qualifiers[UNKNOWN_STRANDS][0])
    restored.features[0].strand=1;restored.features[0].segment_strands=[1]*30
    again=read_bytes(to_genbank(restored),'known.gb')[0]
    assert again.features[0].strand==1 and UNKNOWN_STRANDS not in again.features[0].qualifiers


def edit_record(raw,change):
    record=SeqIO.read(io.StringIO(raw.decode()),'genbank');change(record)
    output=io.StringIO();SeqIO.write(record,output,'genbank');return output.getvalue().encode()


@pytest.mark.parametrize('change',['DNA','bounds','direction','corrupt','duplicates','future','promotion','flags','location_types'])
def test_stale_or_malformed_metadata_never_overrides_current_native_location(change):
    def edit(record):
        f=record.features[0]
        if change=='DNA':record.seq='T'+record.seq[1:];return
        if change=='bounds':f.location=SimpleLocation(21,60,strand=1);return
        if change=='direction':f.location=SimpleLocation(20,60,strand=-1);return
        raw=''.join(f.qualifiers[UNKNOWN_STRANDS][0].split())
        if change=='corrupt':f.qualifiers[UNKNOWN_STRANDS]=['not base64!'];return
        if change=='duplicates':f.qualifiers[UNKNOWN_STRANDS]*=2;return
        payload=json.loads(base64.b64decode(raw))
        if change=='future':payload['v']=2
        elif change=='promotion':payload['strand']=-1
        elif change=='location_types':payload['locations'][0][2]=True
        else:payload['unknown']=['true']
        f.qualifiers[UNKNOWN_STRANDS]=[base64.b64encode(json.dumps(payload).encode()).decode()]
    raw=edit_record(to_genbank(example()),edit);c=read_bytes(raw,'edited.gb')[0]
    assert c.features[0].strand==(-1 if change=='direction' else 1)
    assert c.features[0].segment_strands==[c.features[0].strand]
    assert any('Ignored ac_unknown_strands' in w for w in c.warnings)
    assert UNKNOWN_STRANDS in c.features[0].qualifiers


def test_legacy_known_strands_keep_native_orientation_without_inventing_unknown_history():
    for strand in (1,-1):
        c=example(strand);raw=to_genbank(c);assert UNKNOWN_STRANDS.encode() not in raw
        restored=read_bytes(raw,'legacy.gb')[0];assert effective(restored)==effective(c)


@pytest.mark.parametrize('case',['unknown','mixed','partial','stale'])
def test_library_retains_unknown_observations_without_promoting_them_to_directional_references(tmp_path,case):
    db=tmp_path/'library.db'
    c=example() if case=='unknown' else example(0 if case=='mixed' else 1,[[20,40],[100,130]],[1,-1] if case=='mixed' else [0,1] if case=='partial' else [1,1])
    raw=to_genbank(c)
    if case=='stale':raw=edit_record(raw,lambda r:r.features[0].qualifiers.update({UNKNOWN_STRANDS:['bad marker']}))
    library.ingest(raw,'unknown.gb',source_url='https://example.org/unknown',license_notice='test',path=db)
    assert library.stats(db)['observations']==1 and library.stats(db)['matchable_parts']==0
    with sqlite3.connect(db) as con:assert con.execute('SELECT strand,evidence FROM observations').fetchone()==(c.features[0].strand,'source-annotation')
    with pytest.raises(ValueError,match='no eligible source'):library.reference_export(db)
