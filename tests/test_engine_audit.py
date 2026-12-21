from copy import deepcopy
from pathlib import Path
from types import SimpleNamespace
import hashlib,json,subprocess

import pytest

from auraconstruct.annotate import plannotate
from auraconstruct.model import Construct,Feature
from auraconstruct.sequence_io import to_genbank
from auraconstruct.validation import validate_annotation


def query():return Construct('q','q','ACGT'*100,'linear',[],'query.fa','fasta')


@pytest.fixture
def runtime(monkeypatch):
    state={'mode':'success','calls':0}
    monkeypatch.setattr('auraconstruct.engine.executable',lambda:'/fake/bin/plannotate')
    monkeypatch.setattr('auraconstruct.engine.status',lambda:dict(ready=True,version='pLannotate test',database_version=2,database_fingerprint='b'*64))
    def run(args,**kwargs):
        state['calls']+=1;folder=Path(args[args.index('-o')+1]);assert (folder/'input.fa').read_text()=='>construct\n'+query().sequence+'\n'
        (folder/'raw.csv').write_bytes(b'feature,score\nsource,99.3\n')
        if state['mode']=='timeout':raise subprocess.TimeoutExpired(args,3,output=b'partial\xff',stderr=b'timed out')
        if state['mode']=='oserror':raise OSError('Expected execution error')
        c=query();c.features=[Feature('p','prediction','CDS','cds',[[30,100]],1)]
        if state['mode']=='changed-DNA':c.sequence='T'+c.sequence[1:]
        (folder/'annotated.gbk').write_bytes(to_genbank(c))
        return SimpleNamespace(returncode=2 if state['mode']=='nonzero' else 0,stdout='captured output\n',stderr='Expected failure' if state['mode']=='nonzero' else '')
    monkeypatch.setattr('auraconstruct.annotate.subprocess.run',run)
    return state


@pytest.mark.parametrize('mode',['success','nonzero','timeout','oserror','changed-DNA'])
def test_private_audit_survives_process_and_acceptance_failures_without_altering_query(tmp_path,runtime,mode):
    runtime['mode']=mode;c=query();before=deepcopy(c.to_dict());folder=tmp_path/'audit'
    if mode=='success':assert len(plannotate(c,audit_directory=folder).features)==1
    else:
        with pytest.raises((ValueError,OSError)):plannotate(c,audit_directory=folder)
    manifest=json.loads((folder/'process.json').read_text());assert c.to_dict()==before and runtime['calls']==1
    assert manifest['sequence_sha256']==hashlib.sha256(c.sequence.encode()).hexdigest()
    assert manifest['engine_version']=='pLannotate test' and manifest['database_fingerprint']=='b'*64
    assert manifest['process_status']=={'success':'process-completed','nonzero':'process-failed','timeout':'timeout','oserror':'execution-failed','changed-DNA':'process-completed'}[mode]
    assert 'does not establish accepted annotations' in manifest['note']
    for name,expected in manifest['files'].items():
        data=(folder/name).read_bytes();assert hashlib.sha256(data).hexdigest()==expected['sha256'] and len(data)==expected['bytes']
    assert (folder/'files/raw.csv').read_bytes()==b'feature,score\nsource,99.3\n'
    assert (folder/'files/input.fa').read_text()=='>construct\n'+c.sequence+'\n'
    if mode=='timeout':assert (folder/'stdout.log').read_bytes()==b'partial\xff'


def test_existing_audit_directory_is_never_replaced_or_searched_into(tmp_path,runtime):
    folder=tmp_path/'audit';folder.mkdir();sentinel=folder/'keep.txt';sentinel.write_text('user evidence')
    with pytest.raises(FileExistsError):plannotate(query(),audit_directory=folder)
    assert sentinel.read_text()=='user evidence' and runtime['calls']==0


def test_cli_retains_manifest_link_and_distinguishes_process_completion_from_rejected_output(tmp_path,runtime,monkeypatch,capsys):
    from auraconstruct.cli import main
    source=tmp_path/'source.gb';source.write_bytes(to_genbank(query()));output=tmp_path/'run'
    monkeypatch.setattr('sys.argv',['auraconstruct','validate-annotation',str(source),'-o',str(output),'--retain-engine-output'])
    main();brief=json.loads(capsys.readouterr().out);report=json.loads((output/'report.json').read_text());audit=output/report['engine_audit']['manifest']
    assert brief['engine_audit']==report['engine_audit'] and hashlib.sha256(audit.read_bytes()).hexdigest()==report['engine_audit']['sha256']
    runtime['mode']='changed-DNA';failed=tmp_path/'failed'
    with pytest.raises(ValueError,match='changed the sequence'):validate_annotation(source,failed,retain_engine_output=True)
    failure=json.loads((failed/'report.json').read_text());raw=json.loads((failed/failure['engine_audit']['manifest']).read_text())
    assert failure['status']=='failed' and raw['process_status']=='process-completed' and not (failed/'figure.pptx').exists()


def test_capture_skips_nonregular_entries_and_does_not_dump_environment(tmp_path,monkeypatch):
    from auraconstruct import engine_audit
    monkeypatch.setenv('AURACONSTRUCT_TEST_SECRET','do-not-capture-environment')
    temporary=tmp_path/'process';temporary.mkdir();(temporary/'raw.gbk').write_bytes(b'raw engine bytes')
    external=tmp_path/'outside';external.write_text('private outside file');(temporary/'link').symlink_to(external);(temporary/'nested').mkdir()
    root=engine_audit.prepare(tmp_path/'audit');engine_audit.capture(root,temporary,{'command':['fake','batch']},status='process-completed',returncode=0)
    manifest=json.loads((root/'process.json').read_text());assert sorted(manifest['omitted_nonregular_entries'])==['link','nested']
    assert not (root/'files/link').exists() and not (root/'files/nested').exists()
    assert 'do-not-capture-environment' not in (root/'process.json').read_text()


@pytest.mark.parametrize('annotator',['pLannotate',' PLANNOTATE '])
def test_native_raw_predictions_cannot_become_independent_library_references(tmp_path,annotator):
    from auraconstruct import library
    c=query();c.features=[Feature('p','raw prediction','CDS','cds',[[20,100]],1,qualifiers={'annotator':[annotator]})]
    db=tmp_path/'library.sqlite3';raw=to_genbank(c)
    result=library.ingest(raw,'raw-engine.gbk',source_url='https://example.org/derived',license_notice='test-only',path=db)
    assert result['total']['observations']==1 and result['total']['matchable_parts']==0
    with pytest.raises(ValueError):library.reference_export(db)
    import sqlite3
    with sqlite3.connect(db) as connection:
        assert connection.execute('SELECT evidence FROM observations').fetchone()[0]=='predicted'
        # Legacy misclassification is rechecked without deleting the observation.
        connection.execute("UPDATE observations SET evidence='source-annotation'")
    assert library.stats(db)['observations']==1 and library.stats(db)['matchable_parts']==0
