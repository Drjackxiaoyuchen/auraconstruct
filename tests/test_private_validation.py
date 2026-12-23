"""Explicit pinned searches retain separate source and prediction evidence."""
from copy import deepcopy
import hashlib,json,subprocess
from pathlib import Path
from types import SimpleNamespace
from zipfile import ZipFile

import pytest

from auraconstruct import engine,library_index
from auraconstruct.annotate import plannotate
from auraconstruct.model import Construct,Feature
from auraconstruct.sequence_io import to_genbank,from_dict
from auraconstruct.validation import validate_annotation

PIN='b'*64


def query():return Construct('q','q','ACGT'*100,'linear',[Feature('old','imported','CDS','cds',[[20,80]],1)],'source.gb','genbank')


@pytest.fixture
def runtime(tmp_path,monkeypatch):
    source=query();digest=hashlib.sha256(source.sequence.encode()).hexdigest()
    selected=dict(ready=True,index_fingerprint=PIN,config=str(tmp_path/'databases.yml'),engine_version='pLannotate 2.0.0',
                  reference_revision='c'*64,metadata_revision='d'*64,reference_metadata='verified',freshness='not_checked',
                  reference_selection=dict(policy='exclude-record-sequence-sha256-v1',excluded_sequence_sha256=[digest],excluded_records=1,excluded_observations=1))
    state={'selected':selected,'batch_calls':0,'verifications':0,'predictions':1}
    def verify(*a,**kw):state['verifications']+=1;return deepcopy(state['selected'])
    monkeypatch.setattr(library_index,'index_status',verify)
    monkeypatch.setattr(engine,'executable',lambda:'/isolated/bin/plannotate')
    monkeypatch.setattr(engine.shutil,'which',lambda *a,**kw:'/isolated/bin/blastn')
    monkeypatch.setattr(engine,'status',lambda:pytest.fail('Explicit private search must not probe builtin databases.'))
    def run(args,**kwargs):
        assert kwargs['env']['PYTHONNOUSERSITE']=='1'
        if args[1:] == ['--version']:return SimpleNamespace(returncode=0,stdout='pLannotate 2.0.0\n',stderr='')
        assert args[1]=='batch' and args[args.index('-y')+1]==selected['config'] and '--linear' in args
        assert Path(args[args.index('-i')+1]).read_text()=='>construct\n'+source.sequence+'\n'
        state['batch_calls']+=1
        if state.get('mutate'):state['selected']={'ready':False,'reason':'Index checksum mismatch'}
        predicted=deepcopy(source);predicted.features=[Feature('p','prediction','CDS','cds',[[100,160]],-1)] if state['predictions'] else []
        if state.get('change')=='DNA':predicted.sequence='T'+predicted.sequence[1:]
        if state.get('change')=='topology':predicted.topology='circular'
        (Path(args[args.index('-o')+1])/'annotated.gbk').write_bytes(to_genbank(predicted))
        return SimpleNamespace(returncode=0,stdout='',stderr='')
    monkeypatch.setattr(engine.subprocess,'run',run)
    return state


@pytest.mark.parametrize('in_mask',[True,False])
def test_explicit_search_pins_real_arguments_and_separates_imports_predictions_and_mask_claim(runtime,in_mask):
    state=runtime
    if not in_mask:state['selected'].pop('reference_selection')
    original=query();before=deepcopy(original.to_dict());result=plannotate(original,index_directory='/private/index',index_fingerprint=PIN.upper())
    assert original.to_dict()==before and result.to_dict()['features'][0]==before['features'][0]
    assert state['batch_calls']==1 and state['verifications']==2
    prediction=result.features[1];assert prediction.source=='pLannotate-prediction' and prediction.qualifiers['ac_db_fingerprint']==[PIN]
    claim=result.provenance['annotation_runs'][0]['private_index'];assert claim['query_sequence_in_exclusion_mask']==in_mask
    assert claim['freshness']=='not_checked' and claim['index_fingerprint']==PIN
    assert json.loads(prediction.qualifiers['ac_private_index'][0])==claim


def test_changed_index_after_search_prevents_any_merge_or_success_claim(runtime):
    runtime['mutate']=True;c=query();before=c.to_dict()
    with pytest.raises(ValueError,match='checksum mismatch'):plannotate(c,index_directory='/private/index',index_fingerprint=PIN)
    assert c.to_dict()==before and runtime['batch_calls']==1


@pytest.mark.parametrize('change',['DNA','topology'])
def test_private_engine_cannot_change_query_framing(runtime,change):
    runtime['change']=change;c=query();before=c.to_dict()
    with pytest.raises(ValueError,match='changed the '+('sequence' if change=='DNA' else 'topology')):plannotate(c,index_directory='/private/index',index_fingerprint=PIN)
    assert c.to_dict()==before


@pytest.mark.parametrize('failure',['invalid-pin','missing-index','wrong-pin','missing-blast','wrong-version'])
def test_unready_or_mismatched_private_index_never_falls_back_to_builtin_search(runtime,monkeypatch,failure):
    pin=PIN
    if failure=='invalid-pin':pin='bad'
    elif failure=='missing-index':runtime['selected']={'ready':False,'reason':'Missing index'}
    elif failure=='wrong-pin':pin='a'*64
    elif failure=='missing-blast':monkeypatch.setattr(engine.shutil,'which',lambda *a,**kw:None)
    elif failure=='wrong-version':runtime['selected']['engine_version']='pLannotate other'
    with pytest.raises(ValueError):plannotate(query(),index_directory='/private/index',index_fingerprint=pin)
    assert runtime['batch_calls']==0


@pytest.mark.parametrize('missing',['directory','fingerprint'])
def test_incomplete_selection_fails_before_engine_or_output_creation(tmp_path,monkeypatch,missing):
    source=tmp_path/'source.gb';source.write_bytes(to_genbank(query()));options=dict(index_directory='/private/index',index_fingerprint=PIN);options['index_'+missing]=None
    monkeypatch.setattr(engine,'executable',lambda:pytest.fail('Incomplete request must not probe engine.'))
    with pytest.raises(ValueError,match='both'):plannotate(query(),**options)
    with pytest.raises(ValueError,match='both'):validate_annotation(source,tmp_path/'run',**options)
    assert not (tmp_path/'run').exists()


@pytest.mark.parametrize('predictions',[0,1])
def test_validation_uses_dna_only_and_saves_exact_private_selection_even_without_hits(tmp_path,runtime,predictions):
    runtime['predictions']=predictions;source=tmp_path/'source.gb';source.write_bytes(to_genbank(query()));output=tmp_path/'run'
    report=validate_annotation(source,output,index_directory='/private/index',index_fingerprint=PIN)
    assert report['withheld_features']==1 and report['engine_input_features']==0 and report['predictions']==predictions
    assert report['private_index_request']==dict(directory='/private/index',fingerprint=PIN)
    saved=from_dict(json.loads((output/'predicted.json').read_text()));claim=report['annotation_runs'][0]['private_index']
    assert saved.provenance['annotation_runs'][0]['private_index']==claim and claim['query_sequence_in_exclusion_mask']
    with ZipFile(output/'figure.pptx') as archive:
        notes=archive.read('ppt/notesSlides/notesSlide1.xml').decode();assert PIN in notes and 'query_sequence_in_exclusion_mask' in notes
    for name,digest in report['artifact_sha256'].items():assert hashlib.sha256((output/name).read_bytes()).hexdigest()==digest


def test_failed_private_verification_is_a_failed_validation_report_not_a_default_search(tmp_path,runtime):
    runtime['selected']={'ready':False,'reason':'Checksum mismatch'};source=tmp_path/'source.gb';source.write_bytes(to_genbank(query()));output=tmp_path/'run'
    with pytest.raises(ValueError,match='verification failed'):validate_annotation(source,output,index_directory='/private/index',index_fingerprint=PIN)
    report=json.loads((output/'report.json').read_text());assert report['status']=='failed' and report['private_index_request']['fingerprint']==PIN
    assert runtime['batch_calls']==0 and not (output/'figure.pptx').exists()


def test_cli_passes_pinned_private_selection_explicitly(tmp_path,monkeypatch,capsys):
    from auraconstruct.cli import main
    def validate(*args,**kwargs):
        assert kwargs['index_directory']==tmp_path and kwargs['index_fingerprint']==PIN
        return dict(status='completed',predictions=0,comparison=dict(assessment_available=False,assessment_note='No reference CDS',summary={}))
    monkeypatch.setattr('auraconstruct.validation.validate_annotation',validate)
    monkeypatch.setattr('sys.argv',['auraconstruct','validate-annotation','source.gb','-o',str(tmp_path/'out'),'--private-index',str(tmp_path),'--index-fingerprint',PIN])
    main();assert json.loads(capsys.readouterr().out)['status']=='completed'


@pytest.mark.parametrize('mask',['absent','different-query'])
def test_required_query_exclusion_rejects_before_batch_or_audit_creation(runtime,tmp_path,mask):
    if mask=='absent':runtime['selected'].pop('reference_selection')
    else:runtime['selected']['reference_selection']['excluded_sequence_sha256']=['f'*64]
    c=query();before=deepcopy(c.to_dict());selected=deepcopy(runtime['selected']);audit=tmp_path/'audit'
    with pytest.raises(ValueError,match='does not include this complete query DNA'):
        plannotate(c,index_directory='/private/index',index_fingerprint=PIN,audit_directory=audit,require_query_exclusion=True)
    assert runtime['batch_calls']==0 and c.to_dict()==before and runtime['selected']==selected and not audit.exists()


@pytest.mark.parametrize('predictions',[0,1])
def test_required_masked_validation_retains_requirement_separately_from_query_identity_claim(runtime,tmp_path,predictions):
    runtime['predictions']=predictions;source=tmp_path/'source.gb';source.write_bytes(to_genbank(query()));output=tmp_path/'run'
    report=validate_annotation(source,output,index_directory='/private/index',index_fingerprint=PIN,require_query_exclusion=True,retain_engine_output=True)
    assert report['query_exclusion_required'] and report['engine_input_features']==0 and runtime['batch_calls']==1
    run=report['annotation_runs'][0];assert run['query_exclusion_required'] and run['private_index']['query_sequence_in_exclusion_mask']
    saved=from_dict(json.loads((output/'predicted.json').read_text()));assert saved.provenance['annotation_runs'][0]==run
    manifest=output/report['engine_audit']['manifest'];process=json.loads(manifest.read_text())
    assert process['query_exclusion_required'] and process['sequence_sha256']==hashlib.sha256(query().sequence.encode()).hexdigest()
    assert hashlib.sha256(manifest.read_bytes()).hexdigest()==report['engine_audit']['sha256']


def test_unmasked_validation_records_failed_requirement_without_search_outputs(runtime,tmp_path):
    runtime['selected'].pop('reference_selection');source=tmp_path/'source.gb';source.write_bytes(to_genbank(query()));output=tmp_path/'run'
    with pytest.raises(ValueError,match='exclusion mask does not include'):
        validate_annotation(source,output,index_directory='/private/index',index_fingerprint=PIN,require_query_exclusion=True,retain_engine_output=True)
    report=json.loads((output/'report.json').read_text())
    assert report['status']=='failed' and report['query_exclusion_required'] and runtime['batch_calls']==0
    assert not (output/'engine-output').exists() and 'engine_audit' not in report and 'comparison' not in report
    assert not (output/'predicted.json').exists() and not (output/'figure.pptx').exists()


def test_requirement_without_explicit_private_selection_stops_before_engine_or_output(tmp_path,monkeypatch):
    source=tmp_path/'source.gb';source.write_bytes(to_genbank(query()))
    monkeypatch.setattr(engine,'executable',lambda:pytest.fail('Invalid request must not probe engine.'))
    with pytest.raises(ValueError,match='explicit private index'):
        plannotate(query(),require_query_exclusion=True)
    with pytest.raises(ValueError,match='explicit private index'):
        validate_annotation(source,tmp_path/'run',require_query_exclusion=True)
    assert not (tmp_path/'run').exists()


def test_cli_passes_required_exclusion_only_when_requested(tmp_path,monkeypatch,capsys):
    from auraconstruct.cli import main
    def validate(*args,**kwargs):
        assert kwargs['require_query_exclusion'] is True and kwargs['index_fingerprint']==PIN
        return dict(status='completed',predictions=0,comparison=dict(assessment_available=False,assessment_note='No reference CDS',summary={}))
    monkeypatch.setattr('auraconstruct.validation.validate_annotation',validate)
    monkeypatch.setattr('sys.argv',['auraconstruct','validate-annotation','source.gb','-o',str(tmp_path/'out'),
        '--private-index',str(tmp_path),'--index-fingerprint',PIN,'--require-query-exclusion'])
    main();assert json.loads(capsys.readouterr().out)['status']=='completed'
