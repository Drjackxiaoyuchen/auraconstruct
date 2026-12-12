"""Read common sequence formats without dropping location or qualifier data."""
from __future__ import annotations

import gzip
import io
import base64
import hashlib
import json
from pathlib import Path
import warnings

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, ExactPosition, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from .model import Construct, Feature, ROLES, infer_role, validate

FORMATS = {".gb": "genbank", ".gbk": "genbank", ".genbank": "genbank",
           ".dna": "snapgene", ".fa": "fasta", ".fas": "fasta", ".fasta": "fasta",
           ".fna": "fasta", ".embl": "embl", ".txt": "raw", ".seq": "raw"}

UNKNOWN_STRANDS='ac_unknown_strands'
FUZZY_BOUNDS='ac_fuzzy_bounds'
_ASCII_WHITESPACE=str.maketrans('', '', ' \t\r\n\v\f')


def _restore_unknown_strands(qualifiers,parts,dna_hash,strand,strands):
    """Restore only uncertainty, bound to the actual DNA and ordered native location."""
    raw=qualifiers[UNKNOWN_STRANDS]
    if len(raw)!=1:raise ValueError('Expected one strand metadata value.')
    payload=json.loads(base64.b64decode(''.join(raw[0].split()),validate=True))
    keys={'v','dna','locations','unknown','feature_unknown'}
    if not isinstance(payload,dict) or set(payload)!=keys or type(payload['v']) is not int or payload['v']!=1:
        raise ValueError('Unknown strand metadata schema.')
    native=[[str(p.start),str(p.end),str(p.strand or 0)] for p in parts]
    flags=payload['unknown']
    if (payload['dna']!=dna_hash or payload['locations']!=native or
        not isinstance(flags,list) or len(flags)!=len(parts) or any(type(x) is not bool for x in flags) or
        type(payload['feature_unknown']) is not bool or not (any(flags) or payload['feature_unknown']) or
        any(flag and s!=1 for flag,s in zip(flags,strands))):
        raise ValueError('Invalid or stale strand metadata.')
    return (0 if payload['feature_unknown'] else strand),[0 if flag else s for flag,s in zip(flags,strands)]


def _restore_fuzzy_bounds(qualifiers,parts,dna_hash):
    """Restore uncertainty only; integer drawing bounds cannot recover endpoint types."""
    raw=qualifiers[FUZZY_BOUNDS]
    if len(raw)!=1:raise ValueError('Expected one boundary metadata value.')
    payload=json.loads(base64.b64decode(''.join(raw[0].split()),validate=True))
    if (not isinstance(payload,dict) or set(payload)!={'v','dna','locations'} or
        type(payload['v']) is not int or payload['v']!=1):
        raise ValueError('Unknown boundary metadata schema.')
    native=[[str(p.start),str(p.end),str(p.strand or 0)] for p in parts]
    if payload['dna']!=dna_hash or payload['locations']!=native:
        raise ValueError('Invalid or stale boundary metadata.')
    return True


def read_bytes(data: bytes, filename: str, fmt: str | None = None) -> list[Construct]:
    if filename.lower().endswith(".gz"):
        # Limit decompression as well as uploaded bytes.
        with gzip.GzipFile(fileobj=io.BytesIO(data)) as handle:
            data = handle.read(20_000_001)
        filename = filename[:-3]
    if len(data) > 20_000_000:
        raise ValueError("Input exceeds 20 MB after decompression. Split it into smaller files.")
    if not data:
        raise ValueError("The sequence file is empty.")
    fmt = fmt or FORMATS.get(Path(filename).suffix.lower())
    if data[:5]==b'\x09\x00\x00\x00\x0e' and data[5:13]==b'SnapGene':
        fmt = "snapgene"
    elif data.lstrip().startswith(b"LOCUS"):
        fmt = "genbank"
    elif data.lstrip().startswith(b">"):
        fmt = "fasta"
    elif data.startswith(b"ID "):
        fmt = "embl"
    fmt = fmt or "raw"
    native=None
    if fmt == "raw":
        text = "".join(data.decode("utf-8-sig").split()).upper()
        records = [SeqRecord(Seq(text), id=Path(filename).stem, name=Path(filename).stem)]
        parse_warnings = []
    else:
        if fmt=='snapgene':
            from .snapgene import prepare_native,verify_native_tags
            prepared,native=prepare_native(data)
            handle=io.BytesIO(prepared)
        else:handle=io.StringIO(data.decode("utf-8-sig"))
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            records = list(SeqIO.parse(handle, fmt))
        parse_warnings = list(dict.fromkeys(str(w.message) for w in caught))
        if native is not None:verify_native_tags(records,native)
    if not records:
        raise ValueError(f"No sequence records found in {filename}.")
    return [from_record(r, filename, fmt, parse_warnings, i,native=native) for i, r in enumerate(records)]


def from_record(record, filename, fmt, parse_warnings=None, index=0,*,native=None):
    fs, notices = [], list(parse_warnings or [])
    repairs=[]
    native_unknown=0
    dna_hash=hashlib.sha256(str(record.seq).upper().encode()).hexdigest()
    for i, f in enumerate(record.features):
        if f.type == "source":
            continue
        if f.location is None:
            notices.append(f"Skipped feature {i + 1}: no usable location.")
            continue
        q = {str(k): [str(vv) for vv in (v if isinstance(v, list) else [v])]
             for k, v in f.qualifiers.items()}
        # Biopython joins wrapped free-text qualifiers with spaces. Repair only
        # our single SHA-256 field, retaining the parsed claim for audit.
        values=q.get('ac_db_fingerprint',[])
        if fmt=='genbank' and len(values)==1:
            original=values[0];compact=original.translate(_ASCII_WHITESPACE)
            if compact!=original and len(compact)==64 and all(ch in '0123456789abcdefABCDEF' for ch in compact):
                q['ac_db_fingerprint']=[compact]
                repairs.append({'kind':'genbank-checksum-wrapping-v1','feature_index':i+1,
                                'qualifier':'ac_db_fingerprint','parsed_value':original,'restored_value':compact})
        label = next((q[k][0] for k in ("label", "gene", "standard_name", "product", "note")
                      if q.get(k)), f.type)
        role, role_source = infer_role(f.type, q, label)
        if q.get("auraconstruct_role", [None])[0] in ROLES:
            role, role_source = q["auraconstruct_role"][0], "saved-project"
        parts = list(f.location.parts)
        strand=f.location.strand or 0;strands=[p.strand or 0 for p in parts]
        if native is not None and native['key'] in q:
            from .snapgene import NATIVE_QUALIFIER
            encoded=q.pop(native['key'])[0];value=native['metadata'][encoded]
            q.setdefault(NATIVE_QUALIFIER,[]).append(encoded)
            if value['directionality'] not in ('1','2'):
                strand=0;strands=[0]*len(parts);native_unknown+=1
            elif strand!=(1 if value['directionality']=='1' else -1) or any(s!=strand for s in strands):
                raise ValueError('Native SnapGene directionality disagrees with the parsed location.')
            if UNKNOWN_STRANDS in q:
                notices.append('Retained GenBank uncertainty metadata as source evidence; native SnapGene directionality controls this import.')
        elif UNKNOWN_STRANDS in q:
            try:strand,strands=_restore_unknown_strands(q,parts,dna_hash,strand,strands)
            except (ValueError,TypeError,KeyError,RecursionError):
                notices.append(f'Ignored {UNKNOWN_STRANDS} on feature {i+1}: invalid or stale metadata; retained parsed location strands.')
        fuzzy = any(not isinstance(p.start, ExactPosition) or not isinstance(p.end, ExactPosition)
                    for p in parts)
        if FUZZY_BOUNDS in q:
            try:fuzzy=_restore_fuzzy_bounds(q,parts,dna_hash) or fuzzy
            except (ValueError,TypeError,KeyError,RecursionError):
                notices.append(f'Ignored {FUZZY_BOUNDS} on feature {i+1}: invalid or stale metadata; retained parsed boundary uncertainty.')
        fs.append(Feature(f"f{i + 1}", label[:240], f.type, role,
                          [[int(p.start), int(p.end)] for p in parts],
                          strand, qualifiers=q, role_source=role_source, fuzzy=fuzzy,
                          source=q.get("auraconstruct_source", ["imported"])[0],
                          module=q.get("auraconstruct_module", [""])[0],
                          segment_strands=strands,
                          caption=q.get("ac_caption", [""])[0],
                          caption_source=q.get("ac_caption_source", ["user-caption"])[0]))
    if not fs:
        notices.append("No annotations found. Use a reference library, pLannotate, or add features manually.")
    if any(f.role_source == "label-heuristic" for f in fs):
        notices.append("Some glyph roles come from label heuristics. Review them in the feature table.")
    if any(f.fuzzy for f in fs):
        notices.append("Fuzzy feature boundaries use their integer bounds for drawing. Original locations remain in qualifiers/export metadata.")
    for f, original in zip(fs, [x for x in record.features if x.type != "source" and x.location is not None]):
        f.qualifiers.setdefault("ac_original_location", [str(original.location)])
    name = next((s for s in [record.name, record.id] if s and not s.startswith("<unknown")), Path(filename).stem)
    c = Construct(f"record-{index + 1}", name,
                  str(record.seq).upper(), record.annotations.get("topology", "unknown"),
                  fs, Path(filename).name, fmt, notices)
    if repairs:
        c.provenance['import_repairs']=repairs
        notices.append(f'Restored whitespace in {len(repairs)} application database fingerprint qualifiers. Original parsed values are retained in project import-repair provenance; this does not verify the database.')
    if native is not None:
        from .snapgene import POLICY
        c.provenance['snapgene_import']={'policy':POLICY,'raw_sha256':native['raw_sha256'],
            'features_in_native_packets':len(native['tags']),'unknown_strand_features':native_unknown}
        if native_unknown:
            notices.append(f'{native_unknown} native SnapGene features have no supported single direction. Raw directionality is retained; their model strands are unknown.')
    description=record.description if record.description not in (".","<unknown description>",name) else ""
    if not description:
        import re
        match=re.search(r"Description:\s*(.*?)(?:YTK Part Type:|Antibiotic Resistance:|$)",str(record.annotations.get("comment","")),re.S)
        description=" ".join(match.group(1).split()) if match else ""
    c.description=description[:300]
    return validate(c)


def to_genbank(c: Construct) -> bytes:
    validate(c)
    r = SeqRecord(Seq(c.sequence), id=c.name.replace(" ", "_")[:64],
                  name=c.name.replace(" ", "_")[:64], description=c.description or "AuraConstruct annotated sequence")
    r.annotations = {"molecule_type": "DNA"}
    if c.topology != "unknown":
        r.annotations["topology"] = c.topology
    dna_hash=hashlib.sha256(c.sequence.encode()).hexdigest()
    for f in c.features:
        strands = f.segment_strands or [f.strand]*len(f.segments)
        locations = [SimpleLocation(a, b, strand=s or None) for (a,b),s in zip(f.segments,strands)]
        loc = locations[0] if len(locations) == 1 else CompoundLocation(locations)
        q = dict(f.qualifiers)
        # Application transport metadata is regenerated; stale copied markers must not
        # undo a later explicit known-strand edit. The input model stays unchanged.
        q.pop(UNKNOWN_STRANDS,None)
        if f.strand==0 or 0 in strands:
            payload={'v':1,'dna':dna_hash,'locations':[[str(a),str(b),str(s or 1)] for (a,b),s in zip(f.segments,strands)],
                     'unknown':[s==0 for s in strands],'feature_unknown':f.strand==0}
            q[UNKNOWN_STRANDS]=[base64.b64encode(json.dumps(payload,separators=(',',':')).encode()).decode()]
        # Retain even invalid/stale source markers when fuzzy is false: silently
        # removing them would make an uncertain reference eligible after export.
        if f.fuzzy:
            payload={'v':1,'dna':dna_hash,'locations':[[str(a),str(b),str(s or 1)] for (a,b),s in zip(f.segments,strands)]}
            q[FUZZY_BOUNDS]=[base64.b64encode(json.dumps(payload,separators=(',',':')).encode()).decode()]
        q.update(label=[f.label], auraconstruct_role=[f.role], auraconstruct_source=[f.source],
                 auraconstruct_module=[f.module], ac_caption=[f.caption],
                 ac_caption_source=[f.caption_source])
        r.features.append(SeqFeature(loc, type=f.type, qualifiers=q))
    output = io.StringIO()
    SeqIO.write(r, output, "genbank")
    return output.getvalue().encode()


def from_dict(d: dict) -> Construct:
    if not isinstance(d, dict):
        raise ValueError("A construct must be a JSON object.")
    fs = [Feature(**{k: v for k, v in f.items() if k in Feature.__dataclass_fields__})
          for f in d.get("features", [])]
    c = Construct(**{k: d[k] for k in Construct.__dataclass_fields__ if k in d and k != "features"}, features=fs)
    return validate(c)
