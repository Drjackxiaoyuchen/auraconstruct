"""Two explicit annotation routes: exact local references and optional pLannotate."""
from __future__ import annotations

from copy import deepcopy
from pathlib import Path
import subprocess
import tempfile
from datetime import datetime, timezone
import hashlib
import json

from Bio.Seq import Seq

from .model import Feature, infer_role, validate
from .sequence_io import read_bytes, UNKNOWN_STRANDS, FUZZY_BOUNDS

EXACT_REFERENCE_POLICY='known-consistent-exact-reference-locations-v2'
EXACT_ORIENTATION_POLICY='palindromic-reference-hit-v1'
EXACT_TYPE_POLICY='coincident-reference-feature-types-v1'


def exact_annotate(construct, reference_bytes: bytes, reference_name: str):
    """Exact DNA matches only. A library is user supplied, never a hidden catalog."""
    return exact_annotate_records(construct,read_bytes(reference_bytes,reference_name),reference_name,
                                  reference_sha256=hashlib.sha256(reference_bytes).hexdigest())


def exact_annotate_records(construct,refs,reference_name,*,reference_sha256=None):
    """Match validated in-memory references without a lossy text-format roundtrip."""
    c = deepcopy(construct)
    n = c.length
    target = c.sequence + (c.sequence if c.topology == "circular" else "")
    # A gene and its CDS are separate source assertions, even at the same placement.
    def placement(f):return (tuple(map(tuple,f.segments)),f.strand,f.label)
    existing = {(*placement(f),f.type) for f in c.features}
    used_ids={f.id for f in c.features};next_id=len(c.features)+1
    placements={}
    for f in c.features:placements.setdefault(placement(f),[]).append(f)
    excluded=[];orientation_hits=[];type_groups={};new_matches={}
    for record_index,ref in enumerate(refs,1):
        ref_hash=hashlib.sha256(ref.sequence.encode()).hexdigest()
        candidates = [(ref.name, ref.sequence, "misc_feature", {}, None, None,None)] if not ref.features else []
        for f in ref.features:
            # Biopython extraction respects the biological order of join segments.
            strands = f.segment_strands or [f.strand]*len(f.segments)
            reason=('fuzzy-boundaries' if f.fuzzy else
                    'fuzzy-uncertainty-marker' if FUZZY_BOUNDS in f.qualifiers else
                    'uncertainty-marker' if UNKNOWN_STRANDS in f.qualifiers else
                    'unknown-or-mixed-strand' if f.strand not in (-1,1) else
                    'inconsistent-segment-strands' if any(s!=f.strand for s in strands) else None)
            if reason:
                excluded.append({'record_index':record_index,'record_id':ref.id,'record_name':ref.name,
                    'reference_sequence_sha256':ref_hash,
                    'feature_id':f.id,'label':f.label,'type':f.type,'segments':deepcopy(f.segments),
                    'strand':f.strand,'segment_strands':deepcopy(strands),'fuzzy':f.fuzzy,'reason':reason})
                continue
            seq = "".join(ref.sequence[a:b] if strand != -1 else str(Seq(ref.sequence[a:b]).reverse_complement())
                          for (a, b),strand in zip(f.segments,strands))
            candidates.append((f.label, seq, f.type, f.qualifiers, f.role, f.role_source,f.id))
        for label, seq, kind, q, reference_role, reference_role_source,reference_feature_id in candidates:
            if len(seq) < 12 or len(seq) > n or any(x not in "ACGT" for x in seq):
                continue
            reverse = str(Seq(seq).reverse_complement())
            variants = [(0, seq)] if reverse == seq else [(1, seq), (-1, reverse)]
            for strand, query in variants:
                start = target.find(query)
                while 0 <= start < n:
                    end = start + len(query)
                    segments = [[start, end]] if end <= n else [[start, n], [0, end - n]]
                    if strand == -1 and len(segments) > 1:
                        segments.reverse()
                    base_key = (tuple(map(tuple, segments)), strand, label)
                    key = (*base_key,kind)
                    if key not in existing:
                        role, role_source = (reference_role,reference_role_source) if reference_role else infer_role(kind, q, label)
                        while f'exact-{next_id}' in used_ids:next_id+=1
                        feature_id=f'exact-{next_id}';used_ids.add(feature_id);next_id+=1
                        f = Feature(feature_id, label, kind, role, segments, strand,
                                    source=f"exact-reference:{Path(reference_name).name}", role_source=role_source,
                                    qualifiers={**deepcopy(q), "note": [*q.get('note',[]), "Exact sequence match to user reference; function unverified."]},
                                    segment_strands=[0]*len(segments) if strand==0 else [])
                        if strand==0:
                            f.qualifiers['note'].append('Reference sequence equals its reverse complement; hit orientation is undetermined.')
                            orientation_hits.append({'feature_id':f.id,'label':label,'segments':deepcopy(segments),
                                'reference_record_index':record_index,'reference_record_id':ref.id,
                                'reference_feature_id':reference_feature_id,'reference_part_sha256':hashlib.sha256(seq.encode()).hexdigest()})
                        c.features.append(f)
                        existing.add(key)
                        group=placements.setdefault(base_key,[])
                        if any(other.type!=kind for other in group):type_groups[base_key]=group
                        group.append(f)
                        new_matches[f.id]={'feature_id':f.id,'reference_record_index':record_index,
                            'reference_record_id':ref.id,'reference_record_name':ref.name,
                            'reference_sequence_sha256':ref_hash,'reference_feature_id':reference_feature_id,
                            'reference_part_sha256':hashlib.sha256(seq.encode()).hexdigest()}
                    if len(c.features) > 5000:
                        raise ValueError("Reference produced more than 5,000 features. Use a more specific library.")
                    start = target.find(query, start + 1)
    if type_groups:
        reviews=c.provenance.setdefault('reference_type_reviews',[])
        if not isinstance(reviews,list):raise ValueError('Saved reference type reviews must be a list.')
        groups=[{'label':label,'segments':[list(s) for s in segments],'strand':strand,
            'features':[{'feature_id':f.id,'type':f.type,'source':f.source} for f in group],
            'new_matches':[new_matches[f.id] for f in group if f.id in new_matches]}
            for (segments,strand,label),group in type_groups.items()]
        reviews.append({'policy':EXACT_TYPE_POLICY,'reference_file':Path(reference_name).name,
            'reference_sha256':reference_sha256,'query_sequence_sha256':hashlib.sha256(c.sequence.encode()).hexdigest(),
            'query_topology':c.topology,'time_utc':datetime.now(timezone.utc).isoformat(),
            'coincident_type_groups':groups})
        c.warnings.append(f'Retained distinct feature types at {len(groups)} identical reference-match placements. Review their separate source annotations; coincident coordinates do not establish a biological relationship.')
    if orientation_hits:
        reviews=c.provenance.setdefault('reference_orientation_reviews',[])
        if not isinstance(reviews,list):raise ValueError('Saved reference orientation reviews must be a list.')
        reviews.append({'policy':EXACT_ORIENTATION_POLICY,'reference_file':Path(reference_name).name,
            'reference_sha256':reference_sha256,'query_sequence_sha256':hashlib.sha256(c.sequence.encode()).hexdigest(),
            'query_topology':c.topology,'time_utc':datetime.now(timezone.utc).isoformat(),'ambiguous_hits':orientation_hits})
        c.warnings.append(f'Added {len(orientation_hits)} reference matches with unknown strand: each sequence equals its reverse complement. Review their orientation in context.')
    if excluded:
        reviews=c.provenance.setdefault('reference_exclusion_reviews',[])
        if not isinstance(reviews,list):raise ValueError('Saved reference exclusion reviews must be a list.')
        reviews.append({'policy':EXACT_REFERENCE_POLICY,'reference_file':Path(reference_name).name,
            'reference_sha256':reference_sha256,'query_sequence_sha256':hashlib.sha256(c.sequence.encode()).hexdigest(),
            'query_topology':c.topology,'time_utc':datetime.now(timezone.utc).isoformat(),
            'features_added':len(c.features)-len(construct.features),'excluded_features':excluded})
        c.warnings.append(f'Skipped {len(excluded)} reference features with uncertain locations or inconsistent strands. Review the reference file; no exact boundary was inferred and no direction was inferred for these features.')
    if c.features:c.warnings = [w for w in c.warnings if not w.startswith("No annotations found")]
    else:c.warnings.append('Reference search added no features. Review the references or try pLannotate.')
    c.warnings.append("Reference annotations are exact sequence matches, not experimentally verified functions.")
    return validate(c)


def plannotate_available():
    from .engine import status
    return status()['ready']


def plannotate(construct, timeout=600, *, mode='default',index_directory=None,index_fingerprint=None,audit_directory=None,require_query_exclusion=False,retain_engine_table=False):
    from . import engine,engine_audit
    private=index_directory is not None or index_fingerprint is not None
    if private and (index_directory is None or index_fingerprint is None):
        raise ValueError('Supply both private index directory and fingerprint.')
    if require_query_exclusion and not private:
        raise ValueError('Requiring query exclusion needs an explicit private index and fingerprint.')
    if retain_engine_table and audit_directory is None:
        raise ValueError('Retaining the native engine table requires a private audit directory.')
    executable = engine.executable()
    readiness=engine.private_index_status(index_directory,index_fingerprint) if private else engine.status()
    if not readiness['ready']:raise ValueError(readiness['reason'])
    flags=engine.annotation_flags(mode)
    c = deepcopy(construct)
    if c.topology == "unknown":
        raise ValueError("Set linear or circular topology before running pLannotate.")
    query_sha256=hashlib.sha256(c.sequence.encode()).hexdigest()
    if require_query_exclusion and query_sha256 not in readiness['private_index'].get('reference_selection',{}).get('excluded_sequence_sha256',[]):
        raise ValueError('Private index exclusion mask does not include this complete query DNA SHA-256; '
                         'build a new index with --exclude-sequence-sha256.')
    table_flags=engine.table_flags() if retain_engine_table else []
    audit=engine_audit.prepare(audit_directory)
    with tempfile.TemporaryDirectory(prefix="auraconstruct-") as tmp:
        source = Path(tmp) / "input.fa"
        source.write_text(f">construct\n{c.sequence}\n")
        args = [executable, "batch", "-i", str(source), "-o", tmp, "-f", "annotated", '--cores', '2', *flags, *table_flags]
        if private:args+=['-y',readiness['private_index']['config']]
        if c.topology == "linear":
            args.append("--linear")
        evidence=dict(engine='pLannotate',engine_version=readiness['version'],database_fingerprint=readiness['database_fingerprint'],
                      annotation_mode=mode,command=args,timeout_seconds=timeout,
                      started_utc=datetime.now(timezone.utc).isoformat(),topology=c.topology,
                      sequence_sha256=query_sha256)
        if require_query_exclusion:evidence['query_exclusion_required']=True
        if retain_engine_table:evidence['engine_table_requested']=True
        try:
            result = subprocess.run(args, env=engine.environment(executable),capture_output=True, text=True, timeout=timeout, check=False)
        except subprocess.TimeoutExpired as exc:
            engine_audit.capture(audit,tmp,evidence,stdout=exc.stdout,stderr=exc.stderr,status='timeout',error=exc)
            raise ValueError(f"pLannotate exceeded {timeout} seconds.") from exc
        except OSError as exc:
            engine_audit.capture(audit,tmp,evidence,status='execution-failed',error=exc)
            raise
        engine_audit.capture(audit,tmp,evidence,stdout=result.stdout,stderr=result.stderr,returncode=result.returncode,
                             status='process-completed' if result.returncode==0 else 'process-failed')
        if result.returncode:
            raise ValueError(f"pLannotate failed: {(result.stderr or result.stdout)[-2000:]}")
        if private:engine.pinned_index(index_directory,index_fingerprint)
        if retain_engine_table:
            tables=list(Path(tmp).glob('annotated*.csv'))
            if len(tables)!=1 or tables[0].is_symlink() or not tables[0].is_file():
                raise ValueError('pLannotate did not produce exactly one regular native CSV annotation table.')
        outputs = list(Path(tmp).glob("annotated*.gb*"))
        if len(outputs) != 1:
            raise ValueError("pLannotate did not produce exactly one annotated GenBank file.")
        predicted = read_bytes(outputs[0].read_bytes(), outputs[0].name)[0]
        if predicted.sequence != c.sequence:
            raise ValueError("pLannotate changed the sequence. Results were not merged.")
        if predicted.topology != c.topology:
            raise ValueError("pLannotate changed the topology. Results were not merged.")
        private_metadata=None
        if private:
            private_metadata=deepcopy(readiness['private_index'])
            private_metadata['query_sequence_in_exclusion_mask']=hashlib.sha256(c.sequence.encode()).hexdigest() in private_metadata.get('reference_selection',{}).get('excluded_sequence_sha256',[])
        existing = {(f.label, tuple(map(tuple, f.segments)), f.strand) for f in c.features}
        for f in predicted.features:
            if (f.label, tuple(map(tuple, f.segments)), f.strand) in existing:
                continue
            f.id = f"plann-{len(c.features) + 1}"
            f.source = "pLannotate-prediction"
            f.qualifiers.update(ac_engine_version=[readiness['version']],ac_db_version=[str(readiness['database_version'])],
                                ac_db_fingerprint=[readiness['database_fingerprint']],ac_annotation_mode=[mode])
            if private:f.qualifiers['ac_private_index']=[json.dumps(private_metadata,sort_keys=True)]
            c.features.append(f)
        if c.features:c.warnings=[w for w in c.warnings if not w.startswith('No annotations found')]
        c.warnings.append("pLannotate annotations are sequence-similarity predictions. Review boundaries and function.")
        if not c.features:c.warnings.append('pLannotate found no matching features in this sequence.')
        runs=c.provenance.setdefault('annotation_runs',[])
        runs.append({'engine':'pLannotate','version':readiness['version'],
                     'annotation_mode':mode,'annotation_flags':flags,
                     'database_version':readiness['database_version'],'database_fingerprint':readiness['database_fingerprint'],
                     'time_utc':datetime.now(timezone.utc).isoformat(),'sequence_sha256':hashlib.sha256(c.sequence.encode()).hexdigest(),
                     'topology':c.topology,'features_added':len(c.features)-len(construct.features),
                     'reference':'https://doi.org/10.1093/nar/gkab374'})
        if private:runs[-1]['private_index']=private_metadata
        if require_query_exclusion:runs[-1]['query_exclusion_required']=True
        if retain_engine_table:runs[-1]['engine_table_requested']=True
    return validate(c)
