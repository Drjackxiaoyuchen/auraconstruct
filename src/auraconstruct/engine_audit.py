"""Opt-in private retention of subprocess evidence, before model acceptance."""
from datetime import datetime,timezone
from pathlib import Path
import hashlib,json,shutil


def prepare(directory):
    if directory is None:return None
    root=Path(directory).resolve();root.mkdir(parents=True,exist_ok=False)
    return root


def capture(root,temporary,metadata,*,stdout=None,stderr=None,returncode=None,status,error=None):
    if root is None:return
    files=root/'files';files.mkdir()
    omitted=[]
    for path in sorted(Path(temporary).iterdir()):
        if path.is_symlink() or not path.is_file():omitted.append(path.name);continue
        shutil.copyfile(path,files/path.name)
    for name,value in [('stdout.log',stdout),('stderr.log',stderr)]:
        (root/name).write_bytes(value if isinstance(value,bytes) else (value or '').encode('utf-8'))
    manifest={**metadata,'schema_version':1,'process_status':status,'returncode':returncode,
              'finished_utc':datetime.now(timezone.utc).isoformat(),
              'note':'Subprocess evidence only; process completion does not establish accepted annotations. '
                     'Consult the validation report for DNA/topology checks and final status. '
                     'Only immediate regular files are retained; environment variables are not captured.',
              'omitted_nonregular_entries':omitted,
              'files':{str(p.relative_to(root)):{'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'bytes':p.stat().st_size}
                       for p in sorted(root.rglob('*')) if p.is_file()}}
    if error is not None:manifest['error']=str(error)
    (root/'process.json').write_text(json.dumps(manifest,indent=2))
