"""Leader strokes avoid tier text without moving DNA or feature evidence."""
from copy import deepcopy
import io
from zipfile import ZipFile
from xml.etree import ElementTree as ET

import pytest

from auraconstruct.demos import load_demo
from auraconstruct.model import Construct,Feature
from auraconstruct.scene import build_pages,W,H
from auraconstruct.singleline import _labels
from auraconstruct.pptx import to_pptx,P,A


def crosses(a,b,box):
    x0,y0,x1,y1=box
    if a[0]==b[0]:return x0<a[0]<x1 and max(min(a[1],b[1]),y0)<min(max(a[1],b[1]),y1)
    assert a[1]==b[1], 'Leaders must have only orthogonal segments.'
    return y0<a[1]<y1 and max(min(a[0],b[0]),x0)<min(max(a[0],b[0]),x1)


def verify(c):
    before=deepcopy(c.to_dict());page=build_pages(c)[0]
    leaders=[p for p in page.items if p.name=='Feature label leader']
    texts=[p for p in page.items if p.kind=='text' and p.group and p.size>=12 and not p.strand_marker]
    assert len(leaders)==len(texts)==len([f for f in c.features if f.visible])
    for leader in leaders:
        points=[cmd[1:] for cmd in leader.commands]
        for a,b in zip(points,points[1:]):
            assert not any(crosses(a,b,(t.x,t.y,t.x+t.w,t.y+t.h)) for t in texts)
        label=next(t for t in texts if t.group==leader.group)
        assert points[-1]==pytest.approx((label.x+label.w/2,label.y+label.h+2))
    backbone=next(p for p in page.items if p.name=='Continuous DNA backbone')
    assert sum(p.name=='Continuous DNA backbone' for p in page.items)==1
    for p in page.items:assert p.x>=0 and p.y>=0 and p.x+p.w<=W+1 and p.y+p.h<=H+1
    visible=sorted([f for f in c.features if f.visible],key=lambda f:(f.start,f.end,f.id))
    labels,_,_= _labels(visible,1276/c.length,82,1358)
    for label in labels:
        leader=next(p for p in leaders if p.group==label['feature'].id)
        assert leader.commands[0][1:]==pytest.approx((label['anchor'],backbone.y-30))
    assert c.to_dict()==before
    return page


@pytest.mark.parametrize('demo',['myt095','ysd328','ysd328-all'])
def test_complex_public_maps_have_no_leader_strokes_through_label_boxes(demo):
    verify(load_demo(demo))


@pytest.mark.parametrize('count',[1,6,23,36,65])
def test_coincident_and_edge_anchors_use_bounded_channels_without_losing_annotations(count):
    c=Construct('test','test','ACGT'*500,'circular',[],'synthetic.fa','fasta')
    for i in range(count):
        start=0 if i%3==0 else 1980 if i%3==1 else 995
        c.features.append(Feature(str(i),'Long source label '+str(i)+' (fragment)','CDS','cds',[[start,start+20]],(-1,0,1)[i%3]))
    page=verify(c)
    with ZipFile(io.BytesIO(to_pptx([page]))) as archive:
        slide=ET.fromstring(archive.read('ppt/slides/slide1.xml'))
        groups=slide.findall(f'.//{{{P}}}grpSp');assert len(groups)==count
        for group in groups:
            names=[p.get('name') for p in group.findall(f'.//{{{P}}}cNvPr')]
            assert 'Feature label leader' in names
            assert group.findall(f'.//{{{A}}}lnTo') and group.findall(f'.//{{{A}}}t')
        notes=''.join(ET.fromstring(archive.read('ppt/notesSlides/notesSlide1.xml')).itertext())
        assert all(f.label in notes for f in c.features)


def test_joined_and_hidden_features_keep_exact_visible_anchor_and_source_state():
    c=Construct('join','join','ACGT'*500,'circular',[
        Feature('join','joined feature','CDS','cds',[[1900,2000],[0,150]],-1,segment_strands=[-1,-1]),
        Feature('hidden','hidden feature','CDS','cds',[[100,130]],1,visible=False)
    ],'synthetic.gb','genbank')
    page=verify(c);assert {p.group for p in page.items if p.group}=={'join'}
    assert 'hidden feature' not in page.notes
