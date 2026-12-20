"""Comparison never turns retained uncertainty metadata into exact evidence."""
from copy import deepcopy
import hashlib,json

import pytest

from auraconstruct.model import Construct,Feature
from auraconstruct.sequence_io import FUZZY_BOUNDS,UNKNOWN_STRANDS
from auraconstruct.validation import compare_annotations


def construct():
    return Construct('q','q','ACGT'*200,'circular',[
        Feature('a','source A','CDS','cds',[[10,70]],1),
        Feature('b','source B','CDS','cds',[[150,210]],-1)
    ],'source.json','json')


@pytest.mark.parametrize('marker',[FUZZY_BOUNDS,UNKNOWN_STRANDS])
@pytest.mark.parametrize('side',['reference','prediction'])
@pytest.mark.parametrize('value',[[],['not-json'],['{}']])
def test_recorded_uncertainty_cannot_supply_coordinate_candidates_even_with_exact_parsed_geometry(marker,side,value):
    reference=construct();prediction=deepcopy(reference)
    marked=reference if side=='reference' else prediction;marked.features[0].qualifiers[marker]=deepcopy(value)
    before=[deepcopy(c.to_dict()) for c in (reference,prediction)]
    report=compare_annotations(reference,prediction);summary=report['summary']
    assert summary['reference_total']==summary['prediction_total']==2
    assert summary['reference_eligible']==(1 if side=='reference' else 2)
    assert summary['prediction_eligible']==(1 if side=='prediction' else 2)
    assert summary['exact_unambiguous_pairs']==1 and summary['reference_with_candidates']==summary['prediction_with_candidates']==1
    row=report[side+'_features'][0]
    assert 'uncertainty metadata requires review' in row['excluded_reason'] and row['segments']==[[10,70]] and row['strand']==1
    assert [c.to_dict() for c in (reference,prediction)]==before
    # The control without metadata retains its original exact coordinate count.
    assert compare_annotations(construct(),construct())['summary']['exact_unambiguous_pairs']==2


@pytest.mark.parametrize('marker',[FUZZY_BOUNDS,UNKNOWN_STRANDS])
def test_explicit_regulatory_semantics_do_not_override_location_uncertainty(marker):
    reference=construct();reference.features=[Feature('p','source promoter','regulatory','promoter',[[40,80]],1,
        qualifiers={'regulatory_class':['promoter'],marker:['stale metadata']})]
    prediction=deepcopy(reference);prediction.features[0].qualifiers.pop(marker)
    report=compare_annotations(reference,prediction,feature_role='promoter')
    assert report['summary']['reference_total']==1 and report['summary']['reference_eligible']==0
    assert report['summary']['prediction_eligible']==1 and not report['assessment_available']
    assert report['reference_features'][0]['semantic_roles']==['promoter']


def test_saved_review_cli_keeps_raw_uncertainty_and_separate_denominators_without_engine_execution(tmp_path,monkeypatch,capsys):
    from auraconstruct.cli import main
    source=construct();prediction=deepcopy(source);source.features[0].qualifiers[UNKNOWN_STRANDS]=['not-json']
    paths=[]
    for name,c in [('source',source),('prediction',prediction)]:
        p=tmp_path/(name+'.json');p.write_text(json.dumps(c.to_dict()));paths.append(p)
    original=[p.read_bytes() for p in paths];output=tmp_path/'review'
    monkeypatch.setattr('auraconstruct.validation.plannotate',lambda *a,**kw:pytest.fail('Saved review must not run engine.'))
    monkeypatch.setattr('sys.argv',['auraconstruct','review-annotation',str(paths[0]),str(paths[1]),'-o',str(output)])
    main();brief=json.loads(capsys.readouterr().out);report=json.loads((output/'report.json').read_text())
    assert not brief['engine_executed'] and not report['engine_executed']
    summary=report['comparisons']['CDS']['summary'];assert summary['reference_eligible']==1 and summary['prediction_eligible']==2 and summary['exact_unambiguous_pairs']==1
    assert 'strand uncertainty metadata' in report['comparisons']['CDS']['reference_features'][0]['excluded_reason']
    assert (output/'source-input.bin').read_bytes()==original[0] and (output/'prediction-input.bin').read_bytes()==original[1]
    assert [p.read_bytes() for p in paths]==original
    for name,digest in report['artifact_sha256'].items():assert hashlib.sha256((output/name).read_bytes()).hexdigest()==digest
