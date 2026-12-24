from pathlib import Path
from types import SimpleNamespace
import hashlib,json,subprocess

import pytest

from auraconstruct import engine
from auraconstruct.annotate import plannotate
from auraconstruct.model import Construct,Feature
from auraconstruct.sequence_io import to_genbank
from auraconstruct.validation import validate_annotation


def query():return Construct('q','q','ACGT'*100,'linear',[],'source.gb','genbank')


@pytest.fixture
def runtime(monkeypatch):
    state=dict(help='│ --csv -c <bool> Export annotations',mode='success',help_calls=0,batch_calls=0)
    monkeypatch.setattr(engine,'executable',lambda:'/fake/bin/plannotate')
    monkeypatch.setattr(engine,'status',lambda:dict(ready=True,version='pLannotate test',database_version=2,database_fingerprint='b'*64))
    def run(args,**kwargs):
        if args[1:]==['batch','--help']:
            state['help_calls']+=1
            if state['help']=='timeout':raise subprocess.TimeoutExpired(args,20)
            if state['help']=='oserror':raise OSError('Cannot execute help')
            return SimpleNamespace(returncode=2 if state['help']=='nonzero' else 0,stdout=state['help'],stderr='')
        assert args[1]=='batch';state['batch_calls']+=1;state['args']=args;folder=Path(args[args.index('-o')+1])
        c=query()
        if state['mode']!='zero-hits':c.features=[Feature('p','prediction','CDS','cds',[[30,100]],1)]
        if state['mode']=='changed-DNA':c.sequence='T'+c.sequence[1:]
        (folder/'annotated.gbk').write_bytes(to_genbank(c))
        if '--csv' in args and state['mode']!='missing':
            table=folder/'annotated.csv'
            if state['mode']=='symlink':table.symlink_to(folder/'input.fa')
            else:table.write_bytes(b'name,identity\n' if state['mode']=='zero-hits' else b'name,identity\nprediction,98.25\n')
            if state['mode']=='ambiguous':(folder/'annotated-second.csv').write_text('other table')
        return SimpleNamespace(returncode=0,stdout='',stderr='')
    monkeypatch.setattr(engine.subprocess,'run',run)
    return state


@pytest.mark.parametrize('help_text',['  --csv -c Export', '\x1b[32m│ --csv <bool>\x1b[0m', ' -c, --csv Export'])
def test_exact_csv_option_is_capability_gated(runtime,help_text):
    runtime['help']=help_text;assert engine.table_flags()==['--csv'] and runtime['batch_calls']==0


@pytest.mark.parametrize('help_text',['Description mentions --csv here',' --csv-extra Export','timeout','oserror','nonzero'])
def test_unsupported_or_unreadable_help_stops_before_batch_and_audit(runtime,tmp_path,help_text):
    runtime['help']=help_text
    with pytest.raises(ValueError):plannotate(query(),audit_directory=tmp_path/'audit',retain_engine_table=True)
    assert runtime['batch_calls']==0 and not (tmp_path/'audit').exists()


@pytest.mark.parametrize('mode',['success','zero-hits','missing','ambiguous','symlink','changed-DNA'])
def test_native_table_capture_and_acceptance_are_separate(runtime,tmp_path,mode):
    runtime['mode']=mode;source=tmp_path/'source.gb';source.write_bytes(to_genbank(query()));out=tmp_path/'run'
    if mode in ('success','zero-hits'):
        report=validate_annotation(source,out,retain_engine_table=True)
        assert report['status']=='completed' and report['retain_engine_output'] and report['engine_table_requested']
        assert report['annotation_runs'][0]['engine_table_requested'] and report['predictions']==(0 if mode=='zero-hits' else 1)
    else:
        with pytest.raises(ValueError):validate_annotation(source,out,retain_engine_table=True)
        report=json.loads((out/'report.json').read_text());assert report['status']=='failed' and not (out/'figure.pptx').exists()
    manifest=out/report['engine_audit']['manifest'];d=json.loads(manifest.read_text())
    assert d['process_status']=='process-completed' and d['engine_table_requested'] and '--csv' in d['command']
    assert hashlib.sha256(manifest.read_bytes()).hexdigest()==report['engine_audit']['sha256']
    if mode in ('success','zero-hits','changed-DNA'):
        raw=(manifest.parent/'files/annotated.csv').read_bytes()
        assert raw==(b'name,identity\n' if mode=='zero-hits' else b'name,identity\nprediction,98.25\n')
        assert hashlib.sha256(raw).hexdigest()==d['files']['files/annotated.csv']['sha256']
    assert runtime['help_calls']==runtime['batch_calls']==1


def test_table_requires_private_capture_and_default_calls_do_not_probe_help(runtime,tmp_path):
    with pytest.raises(ValueError,match='audit directory'):plannotate(query(),retain_engine_table=True)
    assert runtime['batch_calls']==runtime['help_calls']==0
    result=plannotate(query());assert runtime['help_calls']==0 and '--csv' not in runtime['args']
    assert 'engine_table_requested' not in result.provenance['annotation_runs'][0]


def test_cli_requests_table_and_links_implied_raw_capture(runtime,tmp_path,monkeypatch,capsys):
    from auraconstruct.cli import main
    source=tmp_path/'source.gb';source.write_bytes(to_genbank(query()));out=tmp_path/'run'
    monkeypatch.setattr('sys.argv',['auraconstruct','validate-annotation',str(source),'-o',str(out),'--retain-engine-table'])
    main();brief=json.loads(capsys.readouterr().out);saved=json.loads((out/'report.json').read_text())
    assert brief['engine_audit']==saved['engine_audit'] and saved['engine_table_requested'] and saved['retain_engine_output']
