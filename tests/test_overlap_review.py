from copy import deepcopy
import json

import pytest

from auraconstruct.model import Construct,Feature
from auraconstruct.sequence_io import FUZZY_BOUNDS
from auraconstruct.validation import compare_annotations,review_annotation,COMPARISON_POLICY


def construct(features):
    return Construct('q','q','ACGT'*250,'circular',features,'input.json','json')


def feature(identifier,start,end,*,strand=1):
    return Feature(identifier,identifier,'CDS','cds',[[start,end]],strand)


@pytest.mark.parametrize('interval,ratios,reason',[
    ((125,200),(.75,1),'reference coverage below minimum'),
    ((50,200),(1,2/3),'prediction coverage below minimum'),
    ((125,225),(.75,.75),'both')])
def test_rejected_overlap_reports_both_denominators_without_changing_candidates(interval,ratios,reason):
    source=construct([feature('source',100,200)]);prediction=construct([feature('renamed',*interval)])
    before=deepcopy((source.to_dict(),prediction.to_dict()));report=compare_annotations(source,prediction)
    review=report['unmatched_reference_overlap_review'];row=review['references'][0]['overlaps'][0]
    assert (row['reference_overlap'],row['prediction_overlap'])==ratios
    assert row['reference_bp']==100 and row['prediction_bp']==interval[1]-interval[0]
    assert row['same_strand'] and row['intersection_bp']==min(200,interval[1])-max(100,interval[0])
    assert row['rejection_reasons']==(['reference coverage below minimum','prediction coverage below minimum'] if reason=='both' else [reason])
    assert not report['coordinate_candidates'] and report['summary']['reference_with_candidates']==0
    assert report['comparison_provenance']['policy']==COMPARISON_POLICY
    assert review['policy']=='eligible-positive-overlap-top3-v1'
    assert (source.to_dict(),prediction.to_dict())==before


def test_opposite_strand_overlap_and_empty_results_remain_explicit():
    report=compare_annotations(construct([feature('opposed',100,200),feature('absent',300,400)]),
                               construct([feature('p',100,200,strand=-1)]))
    rows=report['unmatched_reference_overlap_review']['references']
    assert rows[0]['overlaps'][0]['rejection_reasons']==['strand mismatch']
    assert not rows[0]['overlaps'][0]['same_strand']
    assert rows[1]==dict(reference_index=1,overlapping_prediction_count=0,omitted_prediction_count=0,overlaps=[])
    assert not report['coordinate_candidates']


def test_ranking_is_bounded_reports_omissions_and_retains_duplicates_without_label_preference():
    predictions=[feature('exact-but-opposed',100,200,strand=-1),feature('source',110,200),
                 feature('duplicate-a',110,200),feature('duplicate-b',110,200),feature('tiny',199,200)]
    source=construct([feature('source',100,200)]);report=compare_annotations(source,construct(predictions),minimum_overlap=.95)
    row=report['unmatched_reference_overlap_review']['references'][0]
    assert row['overlapping_prediction_count']==5 and row['omitted_prediction_count']==2
    assert [p['prediction_index'] for p in row['overlaps']]==[0,1,2]
    renamed=deepcopy(predictions)
    for f in renamed:f.label='unrelated'
    assert compare_annotations(source,construct(renamed),minimum_overlap=.95)['unmatched_reference_overlap_review']==report['unmatched_reference_overlap_review']
    accepted=compare_annotations(source,construct(predictions),minimum_overlap=.9)
    assert accepted['summary']['reference_with_candidates']==1 and accepted['summary']['unambiguous_pairs']==0
    assert accepted['unmatched_reference_overlap_review']['references']==[]


def test_uncertainty_and_role_conflicts_cannot_reenter_diagnostics():
    uncertain=feature('uncertain',100,200);uncertain.qualifiers[FUZZY_BOUNDS]=[]
    source=construct([feature('source',100,200),uncertain]);predicted=construct([uncertain])
    review=compare_annotations(source,predicted)['unmatched_reference_overlap_review']
    assert len(review['references'])==1 and review['references'][0]['overlapping_prediction_count']==0
    promoter=Feature('s','s','regulatory','promoter',[[100,200]],1,qualifiers={'regulatory_class':['promoter']})
    conflict=deepcopy(promoter);conflict.type='RBS';conflict.id='conflict'
    report=compare_annotations(construct([promoter]),construct([conflict]),feature_role='promoter')
    assert report['prediction_features'][0]['excluded_reason']=='conflicting source semantics'
    assert not report['unmatched_reference_overlap_review']['references'][0]['overlaps']


def test_joined_union_lengths_and_saved_review_preserve_origin_and_never_execute_engine(tmp_path,monkeypatch):
    source=feature('source',900,1000);source.segments=[[900,1000],[0,100],[90,110]]
    predicted=feature('predicted',900,1000);predicted.segments=[[900,1000],[0,50]]
    a=construct([source]);b=construct([predicted]);b.provenance={'annotation_runs':[{'engine':'saved engine','version':'older'}]}
    paths=[]
    for name,c in [('source',a),('prediction',b)]:
        p=tmp_path/(name+'.json');p.write_text(json.dumps(c.to_dict()));paths.append(p)
    original=[p.read_bytes() for p in paths]
    monkeypatch.setattr('auraconstruct.validation.plannotate',lambda *a,**kw:pytest.fail('Saved review must not execute an engine'))
    report=review_annotation(*paths,tmp_path/'review');comparison=report['comparisons']['CDS']
    row=comparison['unmatched_reference_overlap_review']['references'][0]['overlaps'][0]
    assert row['reference_bp']==210 and row['prediction_bp']==row['intersection_bp']==150
    assert row['reference_overlap']==150/210 and row['prediction_overlap']==1
    assert comparison['reference_features'][0]['segments']==source.segments
    assert not report['engine_executed'] and report['saved_prediction_provenance']==b.provenance
    assert [p.read_bytes() for p in paths]==original
