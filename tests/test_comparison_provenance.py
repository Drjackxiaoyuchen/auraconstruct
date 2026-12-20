from copy import deepcopy
import json

import pytest

from auraconstruct import __version__
from auraconstruct.model import Construct,Feature
from auraconstruct.sequence_io import to_genbank,FUZZY_BOUNDS
from auraconstruct.validation import compare_annotations,review_annotation,validate_annotation,COMPARISON_POLICY


def construct():
    return Construct('q','q','ACGT'*100,'linear',[Feature('f','feature','CDS','cds',[[30,90]],1)],'source.gb','genbank')


@pytest.mark.parametrize('uncertain',[False,True])
def test_standalone_provenance_is_current_and_does_not_mutate_inputs_or_share_return_state(uncertain):
    a=construct();b=deepcopy(a)
    if uncertain:a.features[0].qualifiers[FUZZY_BOUNDS]=[]
    before=deepcopy(a.to_dict());report=compare_annotations(a,b)
    assert report['comparison_provenance']==dict(tool='AuraConstruct',version=__version__,policy=COMPARISON_POLICY)
    assert report['summary']['exact_unambiguous_pairs']==(0 if uncertain else 1)
    report['comparison_provenance']['version']='altered caller metadata'
    assert compare_annotations(a,b)['comparison_provenance']['version']==__version__ and a.to_dict()==before


def test_saved_review_identifies_reviewer_without_relabeling_legacy_predictions_or_input_reports(tmp_path,monkeypatch):
    source=construct();predicted=deepcopy(source)
    predicted.provenance={'annotation_runs':[{'engine':'pLannotate','version':'legacy engine','database_version':2}],
                          'comparison_provenance':{'tool':'old external reviewer','policy':'old policy'}}
    paths=[]
    for name,c in [('source',source),('predicted',predicted)]:
        p=tmp_path/(name+'.json');p.write_text(json.dumps(c.to_dict()));paths.append(p)
    original=[p.read_bytes() for p in paths];previous=tmp_path/'older-report.json';previous.write_text('{"summary":{"exact_unambiguous_pairs":99}}')
    legacy_bytes=previous.read_bytes()
    monkeypatch.setattr('auraconstruct.validation.plannotate',lambda *a,**kw:pytest.fail('Saved review must not execute an engine.'))
    report=review_annotation(*paths,tmp_path/'new-review')
    assert report['comparison_provenance']['policy']==COMPARISON_POLICY and report['comparison_provenance']['version']==__version__
    assert all(c['comparison_provenance']==report['comparison_provenance'] for c in report['comparisons'].values())
    assert report['saved_prediction_provenance']==predicted.provenance and not report['engine_executed']
    assert [p.read_bytes() for p in paths]==original and previous.read_bytes()==legacy_bytes
    assert 'comparison_provenance' not in json.loads(previous.read_text())


@pytest.mark.parametrize('success',[True,False])
def test_live_report_records_selected_comparator_separately_from_engine_success(tmp_path,monkeypatch,success):
    c=construct();path=tmp_path/'source.gb';path.write_bytes(to_genbank(c));output=tmp_path/'run'
    def search(query,**kwargs):
        if not success:raise ValueError('Expected engine failure')
        result=deepcopy(query);result.features=deepcopy(c.features);result.provenance={'annotation_runs':[{'engine':'pLannotate','version':'simulated engine'}]};return result
    monkeypatch.setattr('auraconstruct.validation.plannotate',search)
    if success:validate_annotation(path,output)
    else:
        with pytest.raises(ValueError,match='Expected engine failure'):validate_annotation(path,output)
    report=json.loads((output/'report.json').read_text())
    assert report['comparison_provenance']['version']==__version__ and report['comparison_provenance']['policy']==COMPARISON_POLICY
    if success:
        assert report['comparison']['comparison_provenance']==report['comparison_provenance']
        assert report['annotation_runs'][0]['version']=='simulated engine' and report['status']=='completed'
    else:assert report['status']=='failed' and 'comparison' not in report and not (output/'figure.pptx').exists()


def test_cli_saved_review_summary_retains_exact_comparator_identity(tmp_path,monkeypatch,capsys):
    from auraconstruct.cli import main
    paths=[]
    for name in ('source','prediction'):
        p=tmp_path/(name+'.json');p.write_text(json.dumps(construct().to_dict()));paths.append(str(p))
    output=tmp_path/'review';monkeypatch.setattr('sys.argv',['auraconstruct','review-annotation',*paths,'-o',str(output)])
    main();summary=json.loads(capsys.readouterr().out);report=json.loads((output/'report.json').read_text())
    assert summary['comparison_provenance']==report['comparison_provenance'] and not summary['engine_executed']
