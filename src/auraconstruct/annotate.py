"""Two explicit annotation routes: exact local references and optional pLannotate."""
from __future__ import annotations

from copy import deepcopy
from pathlib import Path
import subprocess
import tempfile
from datetime import datetime, timezone
import hashlib

from Bio.Seq import Seq

from .model import Feature, infer_role, validate
from .sequence_io import read_bytes


def exact_annotate(construct, reference_bytes: bytes, reference_name: str):
    """Exact DNA matches only. A library is user supplied, never a hidden catalog."""
    return exact_annotate_records(construct,read_bytes(reference_bytes,reference_name),reference_name)


def exact_annotate_records(construct,refs,reference_name):
    """Match validated in-memory references without a lossy text-format roundtrip."""
    c = deepcopy(construct)
    n = c.length
    target = c.sequence + (c.sequence if c.topology == "circular" else "")
    existing = {(tuple(map(tuple, f.segments)), f.strand, f.label) for f in c.features}
    for ref in refs:
        candidates = [(ref.name, ref.sequence, "misc_feature", {}, None, None)] if not ref.features else []
        for f in ref.features:
            # Biopython extraction respects the biological order of join segments.
            strands = f.segment_strands or [f.strand]*len(f.segments)
            seq = "".join(ref.sequence[a:b] if strand != -1 else str(Seq(ref.sequence[a:b]).reverse_complement())
                          for (a, b),strand in zip(f.segments,strands))
            candidates.append((f.label, seq, f.type, f.qualifiers, f.role, f.role_source))
        for label, seq, kind, q, reference_role, reference_role_source in candidates:
            if len(seq) < 12 or len(seq) > n or any(x not in "ACGT" for x in seq):
                continue
            reverse = str(Seq(seq).reverse_complement())
            variants = [(1, seq)] if reverse == seq else [(1, seq), (-1, reverse)]
            for strand, query in variants:
                start = target.find(query)
                while 0 <= start < n:
                    end = start + len(query)
                    segments = [[start, end]] if end <= n else [[start, n], [0, end - n]]
                    if strand == -1 and len(segments) > 1:
                        segments.reverse()
                    key = (tuple(map(tuple, segments)), strand, label)
                    if key not in existing:
                        role, role_source = (reference_role,reference_role_source) if reference_role else infer_role(kind, q, label)
                        f = Feature(f"exact-{len(c.features) + 1}", label, kind, role, segments, strand,
                                    source=f"exact-reference:{Path(reference_name).name}", role_source=role_source,
                                    qualifiers={**deepcopy(q), "note": [*q.get('note',[]), "Exact sequence match to user reference; function unverified."]})
                        c.features.append(f)
                        existing.add(key)
                    if len(c.features) > 5000:
                        raise ValueError("Reference produced more than 5,000 features. Use a more specific library.")
                    start = target.find(query, start + 1)
    c.warnings = [w for w in c.warnings if not w.startswith("No annotations found")]
    c.warnings.append("Reference annotations are exact sequence matches, not experimentally verified functions.")
    return validate(c)


def plannotate_available():
    from .engine import status
    return status()['ready']


def plannotate(construct, timeout=600, *, mode='default'):
    from . import engine
    executable = engine.executable()
    readiness=engine.status()
    if not readiness['ready']:raise ValueError(readiness['reason'])
    flags=engine.annotation_flags(mode)
    c = deepcopy(construct)
    if c.topology == "unknown":
        raise ValueError("Set linear or circular topology before running pLannotate.")
    with tempfile.TemporaryDirectory(prefix="auraconstruct-") as tmp:
        source = Path(tmp) / "input.fa"
        source.write_text(f">construct\n{c.sequence}\n")
        args = [executable, "batch", "-i", str(source), "-o", tmp, "-f", "annotated", '--cores', '2', *flags]
        if c.topology == "linear":
            args.append("--linear")
        try:
            result = subprocess.run(args, env=engine.environment(executable),capture_output=True, text=True, timeout=timeout, check=False)
        except subprocess.TimeoutExpired as exc:
            raise ValueError(f"pLannotate exceeded {timeout} seconds.") from exc
        if result.returncode:
            raise ValueError(f"pLannotate failed: {(result.stderr or result.stdout)[-2000:]}")
        outputs = list(Path(tmp).glob("annotated*.gb*"))
        if len(outputs) != 1:
            raise ValueError("pLannotate did not produce exactly one annotated GenBank file.")
        predicted = read_bytes(outputs[0].read_bytes(), outputs[0].name)[0]
        if predicted.sequence != c.sequence:
            raise ValueError("pLannotate changed the sequence. Results were not merged.")
        existing = {(f.label, tuple(map(tuple, f.segments)), f.strand) for f in c.features}
        for f in predicted.features:
            if (f.label, tuple(map(tuple, f.segments)), f.strand) in existing:
                continue
            f.id = f"plann-{len(c.features) + 1}"
            f.source = "pLannotate-prediction"
            f.qualifiers.update(ac_engine_version=[readiness['version']],ac_db_version=[str(readiness['database_version'])],
                                ac_db_fingerprint=[readiness['database_fingerprint']],ac_annotation_mode=[mode])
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
    return validate(c)
