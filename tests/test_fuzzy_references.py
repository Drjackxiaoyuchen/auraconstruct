"""Uncertain source boundaries must not become exact parts through an export."""
from copy import deepcopy
import base64
import hashlib
import io
import json
import sqlite3
from zipfile import ZipFile
from xml.etree import ElementTree as ET

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import AfterPosition,BeforePosition,CompoundLocation,ExactPosition,SeqFeature,SimpleLocation
from Bio.SeqRecord import SeqRecord

from auraconstruct import library
from auraconstruct.annotate import exact_annotate,EXACT_REFERENCE_POLICY
from auraconstruct.model import Construct
from auraconstruct.sequence_io import read_bytes,to_genbank,FUZZY_BOUNDS,UNKNOWN_STRANDS
from auraconstruct.server import create_app

DNA='TTGCGTACCGTATGCAAGTC'


def encode(record):
    handle=io.StringIO();SeqIO.write(record,handle,'genbank');return handle.getvalue().encode()


def native(strand=1,joined=False):
    record=SeqRecord(Seq(DNA),id='fuzzy',name='fuzzy',annotations={'molecule_type':'DNA','topology':'circular'})
    location=SimpleLocation(BeforePosition(0),AfterPosition(20),strand=strand)
    if joined:
        parts=[SimpleLocation(BeforePosition(0),10,strand=strand),SimpleLocation(10,AfterPosition(20),strand=strand)]
        location=CompoundLocation(parts if strand==1 else parts[::-1])
    record.features=[SeqFeature(location,type='CDS',qualifiers={'label':['Uncertain part'],'note':['deposited evidence']})]
    return encode(record)


def query():return Construct('q','Query','CCCC'+DNA+'GGGG','linear',[],'query.fa','fasta')


@pytest.mark.parametrize('strand',[-1,1])
@pytest.mark.parametrize('joined',[False,True])
def test_native_fuzzy_bounds_survive_own_roundtrip_and_are_excluded_without_fallback(strand,joined):
    raw=native(strand,joined);source=read_bytes(raw,'source.gb')[0];before=deepcopy(source.to_dict())
    assert source.features[0].fuzzy and FUZZY_BOUNDS.encode() not in raw
    exported=to_genbank(source);restored=read_bytes(exported,'saved.gb')[0];f=restored.features[0]
    assert source.to_dict()==before and restored.sequence==source.sequence and restored.topology==source.topology
    assert (f.fuzzy,f.strand,f.segments,f.segment_strands)==(True,strand,source.features[0].segments,source.features[0].segment_strands)
    assert f.qualifiers['ac_original_location']==source.features[0].qualifiers['ac_original_location']
    # The model knows only that bounds are uncertain. It must not invent < or >.
    parsed=SeqIO.read(io.StringIO(exported.decode()),'genbank')
    assert all(isinstance(p.start,ExactPosition) and isinstance(p.end,ExactPosition) for p in parsed.features[0].location.parts)
    again=read_bytes(to_genbank(restored),'again.gb')[0];assert again.features[0].fuzzy
    for reference in (raw,exported,to_genbank(again)):
        target=query();snapshot=deepcopy(target.to_dict());out=exact_annotate(target,reference,'source.gb')
        assert not out.features and target.to_dict()==snapshot and out.sequence==target.sequence
        review=out.provenance['reference_exclusion_reviews'][0];row=review['excluded_features'][0]
        assert review['policy']==EXACT_REFERENCE_POLICY and review['reference_sha256']==hashlib.sha256(reference).hexdigest()
        assert row['fuzzy'] is True and row['reason']=='fuzzy-boundaries' and row['segments']==f.segments


@pytest.mark.parametrize('change',['DNA','bounds','direction','order','corrupt','duplicates','future','float_version','schema','location_types'])
def test_invalid_fuzzy_marker_keeps_native_geometry_warns_and_stays_ineligible_after_export(change,tmp_path):
    raw=to_genbank(read_bytes(native(joined=True),'source.gb')[0]);record=SeqIO.read(io.StringIO(raw.decode()),'genbank');f=record.features[0]
    payload=json.loads(base64.b64decode(''.join(f.qualifiers[FUZZY_BOUNDS][0].split())))
    if change=='DNA':record.seq=Seq('A'+str(record.seq)[1:])
    elif change=='bounds':f.location=SimpleLocation(1,20,strand=1)
    elif change=='direction':f.location=CompoundLocation([SimpleLocation(int(p.start),int(p.end),strand=-1) for p in f.location.parts])
    elif change=='order':f.location=CompoundLocation(list(f.location.parts)[::-1])
    elif change=='corrupt':f.qualifiers[FUZZY_BOUNDS]=['invalid marker']
    elif change=='duplicates':f.qualifiers[FUZZY_BOUNDS]*=2
    else:
        if change=='future':payload['v']=2
        elif change=='float_version':payload['v']=1.0
        elif change=='schema':payload['extra']=True
        elif change=='location_types':payload['locations'][0][0]=0
        f.qualifiers[FUZZY_BOUNDS]=[base64.b64encode(json.dumps(payload).encode()).decode()]
    edited=encode(record);c=read_bytes(edited,'edited.gb')[0];expected=c.to_dict();assert not c.features[0].fuzzy
    assert any('Ignored '+FUZZY_BOUNDS in w for w in c.warnings)
    saved=to_genbank(c);assert c.to_dict()==expected and FUZZY_BOUNDS.encode() in saved
    restored=read_bytes(saved,'saved.gb')[0];assert not restored.features[0].fuzzy
    assert restored.features[0].segments==c.features[0].segments and restored.features[0].strand==c.features[0].strand
    target=Construct('q','q',c.sequence,'linear',[],'query.fa','fasta')
    out=exact_annotate(target,saved,'saved.gb');assert not out.features
    assert out.provenance['reference_exclusion_reviews'][0]['excluded_features'][0]['reason']=='fuzzy-uncertainty-marker'
    db=tmp_path/'library.db';library.ingest(saved,'edited.gb',source_url='https://example.org/fuzzy',license_notice='synthetic fixture',path=db)
    assert library.stats(db)['matchable_parts']==0 and library.stats(db)['observations']==1
    with pytest.raises(ValueError,match='no eligible source-annotated'):library.reference_export(db)


def test_native_fuzziness_is_retained_even_with_bad_marker():
    record=SeqIO.read(io.StringIO(native().decode()),'genbank');record.features[0].qualifiers[FUZZY_BOUNDS]=['bad']
    c=read_bytes(encode(record),'native.gb')[0];assert c.features[0].fuzzy and any('Ignored '+FUZZY_BOUNDS in w for w in c.warnings)


def test_uncertainty_transports_coexist_wrap_long_locations_and_require_explicit_clear():
    c=read_bytes(native(),'native.gb')[0];f=c.features[0];f.strand=0;f.segment_strands=[0]
    restored=read_bytes(to_genbank(c),'saved.gb')[0];f=restored.features[0]
    assert f.fuzzy and f.strand==0 and f.segment_strands==[0] and {FUZZY_BOUNDS,UNKNOWN_STRANDS}<=set(f.qualifiers)
    assert any(ch.isspace() for ch in f.qualifiers[FUZZY_BOUNDS][0])
    f.fuzzy=False
    assert read_bytes(to_genbank(restored),'still-uncertain.gb')[0].features[0].fuzzy
    f.qualifiers.pop(FUZZY_BOUNDS)
    assert not read_bytes(to_genbank(restored),'cleared.gb')[0].features[0].fuzzy


def test_library_retains_raw_fuzzy_observations_without_eligible_parts(tmp_path):
    db=tmp_path/'library.db';raw=native();before=read_bytes(raw,'source.gb')[0]
    library.ingest(raw,'source.gb',source_url='https://example.org/source',license_notice='synthetic fixture',path=db)
    assert library.stats(db)==dict(sources=1,records=1,parts=1,observations=1,matchable_parts=0)
    with sqlite3.connect(db) as con:
        row=con.execute('SELECT fuzzy,qualifiers,segments,strand FROM observations').fetchone()
        assert row[0]==1 and json.loads(row[1])==before.features[0].qualifiers and json.loads(row[2])==[[0,20]] and row[3]==1
        # Recheck a legacy false flag with a retained marker, without rewriting it.
        q=json.loads(row[1]);q[FUZZY_BOUNDS]=['legacy bad marker'];con.execute('UPDATE observations SET fuzzy=0,qualifiers=?',(json.dumps(q),))
    assert library.stats(db)['matchable_parts']==0


def test_api_roundtrip_keeps_fuzzy_source_and_exclusion_review_in_project_and_native_pptx():
    c=query();c.features=read_bytes(native(),'source.gb')[0].features;c.features[0].segments=[[4,24]]
    client=create_app().test_client();headers={'X-AuraConstruct':'1'};snapshot=deepcopy(c.to_dict())
    response=client.post('/api/annotate',data={'record':json.dumps(snapshot),'reference':(io.BytesIO(native()),'source.gb')},headers=headers,content_type='multipart/form-data')
    assert response.status_code==200;out=response.get_json()['record'];assert out['features']==snapshot['features'] and c.to_dict()==snapshot
    for fmt in ('gb','json','pptx'):
        response=client.post('/api/export/'+fmt,json={'record':out},headers=headers);assert response.status_code==200
        if fmt=='gb':assert read_bytes(response.data,'result.gb')[0].features[0].fuzzy
        elif fmt=='json':assert json.loads(response.data)['records'][0]['provenance']==out['provenance']
        else:
            with ZipFile(io.BytesIO(response.data)) as z:
                notes=''.join(ET.fromstring(z.read('ppt/notesSlides/notesSlide1.xml')).itertext());assert EXACT_REFERENCE_POLICY in notes and 'fuzzy-boundaries' in notes
