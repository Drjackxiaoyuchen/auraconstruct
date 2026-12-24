"""Local, annotation-withheld runs and explicitly limited coordinate comparisons."""
from __future__ import annotations

from collections import Counter
from copy import deepcopy
from datetime import datetime, timezone
import hashlib
import json
import re
from pathlib import Path
from time import monotonic

from .annotate import plannotate
from .model import Construct, ROLES, infer_role
from .pptx import to_pptx
from .scene import build_pages, to_svg
from .sequence_io import read_bytes, to_genbank, from_dict, FUZZY_BOUNDS, UNKNOWN_STRANDS
from . import __version__

COMPARISON_ROLES=('promoter','rbs','terminator','operator','polya_signal','polya_site')
COMPARISON_POLICY='coordinate-agreement-with-retained-uncertainty-v1'


def _comparison_provenance():
    return {'tool':'AuraConstruct','version':__version__,'policy':COMPARISON_POLICY}


def _semantic_roles(feature):
    """Recompute explicit semantics, ignoring saved display roles and label hints."""
    roles=set()
    poly_types={'polyA_signal':'polya_signal','polyA_site':'polya_site'}
    role,reason=infer_role(feature.type,{},'')
    if feature.type in poly_types:roles.add(poly_types[feature.type])
    elif reason=='feature-type' and role!='generic':roles.add(role)
    def values(key):
        items=feature.qualifiers.get(key,[])
        return [items] if isinstance(items,str) else [v for v in items if isinstance(v,str)] if isinstance(items,list) else []
    for value in values('regulatory_class'):
        role,reason=infer_role('regulatory',{'regulatory_class':[value]},'')
        if value.lower()=='polya_signal_sequence':roles.add('polya_signal')
        elif reason=='regulatory-class':roles.add(role)
    terms=set(re.findall(r'(?<![A-Za-z0-9_])SO:\d{7}(?![A-Za-z0-9_])',
                         ' '.join(v for key in ('SO','SO_terms','db_xref') for v in values(key))))
    so_roles={term:role for role,term in ROLES.items() if term}
    so_roles.update({'SO:0000551':'polya_signal','SO:0000553':'polya_site'})
    roles.update(so_roles[term] for term in terms if term in so_roles)
    return roles


def _intervals(feature):
    merged=[]
    for a,b in sorted(feature.segments):
        if b<=a:raise ValueError('Comparison requires nonempty feature intervals.')
        if merged and a<=merged[-1][1]:merged[-1][1]=max(b,merged[-1][1])
        else:merged.append([a,b])
    return merged


def _features(construct,kind,role=None):
    rows=[]
    for index,f in enumerate(construct.features):
        semantics=_semantic_roles(f) if role else set()
        if role:
            display='polya' if role.startswith('polya_') else role
            if role not in semantics and (semantics or f.role!=display):continue
        elif f.type!=kind:continue
        reason=('role not established by source semantics' if role and role not in semantics else
                'conflicting source semantics' if role and len(semantics)>1 else
                'fuzzy boundaries' if f.fuzzy else
                'boundary uncertainty metadata requires review' if FUZZY_BOUNDS in f.qualifiers else
                'strand uncertainty metadata requires review' if UNKNOWN_STRANDS in f.qualifiers else
                'unknown or mixed strand' if f.strand not in (-1,1) or
                any(s!=f.strand for s in f.segment_strands) else None)
        rows.append({'index':index,'id':f.id,'label':f.label,'segments':deepcopy(f.segments),
                     'strand':f.strand,'excluded_reason':reason,'intervals':_intervals(f)})
        if role:rows[-1].update(type=f.type,display_role=f.role,semantic_roles=sorted(semantics))
    return rows


def _check_options(feature_type,minimum_overlap,feature_role=None):
    if not 0<minimum_overlap<=1:raise ValueError('Minimum reciprocal overlap must be greater than 0 and at most 1.')
    if feature_role is not None:
        if feature_role not in COMPARISON_ROLES:raise ValueError('Unknown comparison role: '+str(feature_role))
        if feature_type is not None:raise ValueError('Choose either a feature type or a regulatory role, not both.')
    elif feature_type is not None and not feature_type:raise ValueError('Choose a GenBank feature type to compare.')


def _unmatched_overlap_review(references,predictions,minimum_overlap):
    """Bounded coordinate diagnostics; never promote a rejected overlap to a candidate."""
    rows=[]
    def rank(row):return (-min(row['reference_overlap'],row['prediction_overlap']),
                          -max(row['reference_overlap'],row['prediction_overlap']),row['prediction_index'])
    for reference in references:
        best=[];count=0;nr=sum(b-a for a,b in reference['intervals'])
        for prediction in predictions:
            shared=sum(max(0,min(b,d)-max(a,c)) for a,b in reference['intervals'] for c,d in prediction['intervals'])
            if not shared:continue
            np=sum(b-a for a,b in prediction['intervals']);ro=shared/nr;po=shared/np
            same=reference['strand']==prediction['strand'];reasons=[]
            if not same:reasons.append('strand mismatch')
            if ro<minimum_overlap:reasons.append('reference coverage below minimum')
            if po<minimum_overlap:reasons.append('prediction coverage below minimum')
            row={'prediction_index':prediction['index'],'intersection_bp':shared,
                 'reference_bp':nr,'prediction_bp':np,'reference_overlap':ro,'prediction_overlap':po,
                 'same_strand':same,'rejection_reasons':reasons}
            count+=1;best=sorted([*best,row],key=rank)[:3]
        rows.append({'reference_index':reference['index'],'overlapping_prediction_count':count,
                     'omitted_prediction_count':max(0,count-3),'overlaps':best})
    return {'policy':'eligible-positive-overlap-top3-v1','limit_per_reference':3,
            'ranking':'Descending minimum reciprocal coverage, then maximum coverage, then ascending prediction index; '
                      'labels and strand agreement are not ranking criteria.',
            'references':rows,
            'note':'Diagnostics for eligible reference features without candidates only. Positive interval-union overlaps '
                   'with otherwise eligible predictions of the selected type/role are shown on either known strand. '
                   'Excluded uncertainty/semantic conflicts and zero overlaps are not ranked. '
                   'No alignment, label matching, functional equivalence or candidate promotion is performed; '
                   'counts and thresholds are unchanged. Truncation and no overlapping predictions remain explicit.'}


def compare_annotations(reference,predicted,feature_type=None,minimum_overlap=.9,*,feature_role=None):
    """Compare explicit type/role and known-strand coverage, without claiming accuracy."""
    if reference.sequence!=predicted.sequence or reference.topology!=predicted.topology:
        raise ValueError('Comparison requires identical DNA and topology; no rotation or realignment is performed.')
    _check_options(feature_type,minimum_overlap,feature_role)
    if feature_type is None and feature_role is None:feature_type='CDS'
    refs=_features(reference,feature_type,feature_role);preds=_features(predicted,feature_type,feature_role)
    eligible_refs=[f for f in refs if not f['excluded_reason']]
    eligible_preds=[f for f in preds if not f['excluded_reason']]
    if len(eligible_refs)*len(eligible_preds)>1_000_000:
        raise ValueError('Comparison exceeds one million feature pairs; select a narrower feature type.')
    pairs=[]
    for r in eligible_refs:
        for p in eligible_preds:
            if r['strand']!=p['strand']:continue
            shared=sum(max(0,min(b,d)-max(a,c)) for a,b in r['intervals'] for c,d in p['intervals'])
            nr=sum(b-a for a,b in r['intervals']);np=sum(b-a for a,b in p['intervals'])
            if shared/nr>=minimum_overlap and shared/np>=minimum_overlap:
                pairs.append({'reference_index':r['index'],'prediction_index':p['index'],
                              'intersection_bp':shared,'reference_overlap':shared/nr,'prediction_overlap':shared/np,
                              'exact_interval_coverage':r['intervals']==p['intervals']})
    rc=Counter(p['reference_index'] for p in pairs);pc=Counter(p['prediction_index'] for p in pairs)
    # Do not silently assign duplicate/overlapping annotations to a single best-looking pair.
    unique=[p for p in pairs if rc[p['reference_index']]==pc[p['prediction_index']]==1]
    unmatched=[r for r in eligible_refs if r['index'] not in rc]
    return {'feature_type':None if feature_role else feature_type,'feature_role':feature_role,
            'comparison_provenance':_comparison_provenance(),
            'selection_basis':'explicit-source-semantics-v1' if feature_role else 'exact-feature-type',
            'minimum_reciprocal_overlap':minimum_overlap,
            'assessment_available':bool(eligible_refs),
            'assessment_note':('Coordinate candidates require review; this is not an accuracy estimate.' if eligible_refs else
                               'No eligible reference features for this selection; coordinate agreement cannot be assessed.'),
            'coordinate_system':'0-based half-open; original ordered segments retained',
            'reference_features':refs,'prediction_features':preds,'coordinate_candidates':pairs,
            'unambiguous_pairs':unique,
            'unmatched_reference_features':unmatched,
            'unmatched_reference_overlap_review':_unmatched_overlap_review(unmatched,eligible_preds,minimum_overlap),
            'unmatched_prediction_features':[p for p in eligible_preds if p['index'] not in pc],
            'summary':{'reference_total':len(refs),'prediction_total':len(preds),
                       'reference_eligible':len(eligible_refs),'prediction_eligible':len(eligible_preds),
                       'reference_with_candidates':len(rc),'prediction_with_candidates':len(pc),
                       'unambiguous_pairs':len(unique),'exact_unambiguous_pairs':sum(p['exact_interval_coverage'] for p in unique),
                       'ambiguous_reference_indices':sorted(i for i,n in rc.items() if n>1),
                       'ambiguous_prediction_indices':sorted(i for i,n in pc.items() if n>1)},
            'interpretation':'Coordinate agreement only. Names are not matching criteria. Counts are features, not genes or verified functions. '
                             'Deposited annotations may be incomplete or wrong; unmatched predictions are not established false positives. '
                             'Fuzzy/unknown/mixed-strand features and features carrying boundary/strand uncertainty metadata are excluded from agreement counts. '
                             'Metadata presence does not establish validity or recover missing uncertainty. Duplicates and ambiguous overlaps remain explicit. '
                             'Role selection uses explicit feature types, regulatory_class or exact SO terms; label/display-only roles and semantic conflicts are excluded.'}


def _review_input(path):
    path=Path(path);raw=path.read_bytes()
    if path.suffix.lower()=='.json':
        data=json.loads(raw)
        if isinstance(data,dict) and 'records' in data:
            records=data['records']
            if not isinstance(records,list) or len(records)!=1:
                raise ValueError('Review requires exactly one sequence record per input file.')
            data=records[0]
        return raw,from_dict(data)
    records=read_bytes(raw,path.name)
    if len(records)!=1:raise ValueError('Review requires exactly one sequence record per input file.')
    return raw,records[0]


def review_annotation(input_path,predicted_path,output_dir,*,minimum_overlap=.9):
    """Audit supplied saved results across all selections, without executing an engine."""
    _check_options(None,minimum_overlap)
    raw,reference=_review_input(input_path);predicted_raw,predicted=_review_input(predicted_path)
    comparisons={'CDS':compare_annotations(reference,predicted,minimum_overlap=minimum_overlap)}
    comparisons.update({role:compare_annotations(reference,predicted,minimum_overlap=minimum_overlap,feature_role=role)
                        for role in COMPARISON_ROLES})
    # Reject incompatible inputs before creating output; never replace an earlier review.
    output_dir=Path(output_dir);output_dir.mkdir(parents=True,exist_ok=False)
    report={'schema_version':1,'status':'running','review_kind':'saved-result-coordinate-review',
            'comparison_provenance':_comparison_provenance(),
            'engine_executed':False,'reviewed_utc':datetime.now(timezone.utc).isoformat(),
            'source_input':{'name':Path(input_path).name,'sha256':hashlib.sha256(raw).hexdigest(),'features':len(reference.features)},
            'prediction_input':{'name':Path(predicted_path).name,'sha256':hashlib.sha256(predicted_raw).hexdigest(),'features':len(predicted.features)},
            'sequence_sha256':hashlib.sha256(reference.sequence.encode()).hexdigest(),
            'length':reference.length,'topology':reference.topology,
            'saved_prediction_provenance':deepcopy(predicted.provenance),'comparisons':comparisons,
            'note':'Review of supplied files only. Saved provenance is an unverified source claim; no annotation engine was executed. '
                   'Coordinate candidates do not verify function or establish annotation accuracy.'}
    report_path=output_dir/'report.json'
    try:
        (output_dir/'source-input.bin').write_bytes(raw)
        (output_dir/'prediction-input.bin').write_bytes(predicted_raw)
        report.update(status='completed',artifact_sha256={'source-input.bin':hashlib.sha256(raw).hexdigest(),
                                                        'prediction-input.bin':hashlib.sha256(predicted_raw).hexdigest()})
    except OSError as exc:
        report.update(status='failed',error=str(exc),error_type=type(exc).__name__);raise
    finally:report_path.write_text(json.dumps(report,indent=2))
    return report


def validate_annotation(input_path,output_dir,*,topology=None,feature_type=None,minimum_overlap=.9,annotation_mode='default',feature_role=None,index_directory=None,index_fingerprint=None,retain_engine_output=False,require_query_exclusion=False,retain_engine_table=False):
    """Run pLannotate on DNA alone; retain the original for comparison only afterwards."""
    input_path=Path(input_path);output_dir=Path(output_dir)
    raw=input_path.read_bytes();records=read_bytes(raw,input_path.name)
    if len(records)!=1:raise ValueError('Validation requires exactly one sequence record per input file.')
    reference=records[0]
    if topology:reference.topology=topology
    if reference.topology not in ('linear','circular'):raise ValueError('Set linear or circular topology before validation.')
    # Validate comparison options before starting a potentially long search.
    _check_options(feature_type,minimum_overlap,feature_role)
    if annotation_mode not in ('default','detailed'):raise ValueError('Unknown annotation mode: '+str(annotation_mode))
    private=index_directory is not None or index_fingerprint is not None
    if private and (index_directory is None or not isinstance(index_fingerprint,str) or not re.fullmatch('[0-9a-fA-F]{64}',index_fingerprint)):
        raise ValueError('Supply both private index directory and its 64-character fingerprint.')
    if require_query_exclusion and not private:
        raise ValueError('Requiring query exclusion needs an explicit private index and fingerprint.')
    if retain_engine_table:retain_engine_output=True
    output_dir.mkdir(parents=True,exist_ok=False)
    query=Construct(reference.id,reference.name,reference.sequence,reference.topology,[],input_path.name,'fasta')
    report={'schema_version':1,'status':'running','started_utc':datetime.now(timezone.utc).isoformat(),
            'comparison_provenance':_comparison_provenance(),
            'input_name':input_path.name,'input_raw_sha256':hashlib.sha256(raw).hexdigest(),
            'sequence_sha256':hashlib.sha256(query.sequence.encode()).hexdigest(),'length':query.length,
            'topology':query.topology,'withheld_features':len(reference.features),'engine_input_features':0,
            'annotation_mode':annotation_mode}
    report['source_feature_types']=dict(Counter(f.type for f in reference.features))
    if retain_engine_output:report['retain_engine_output']=True
    if require_query_exclusion:report['query_exclusion_required']=True
    if retain_engine_table:report['engine_table_requested']=True
    if private:report['private_index_request']={'directory':str(Path(index_directory).resolve()),'fingerprint':index_fingerprint.lower()}
    report_path=output_dir/'report.json'
    def save():report_path.write_text(json.dumps(report,indent=2))
    save();started=monotonic()
    try:
        (output_dir/'source-input.bin').write_bytes(raw)
        (output_dir/'query.fa').write_text('>query\n'+query.sequence+'\n')
        options={'mode':annotation_mode}
        if private:options.update(index_directory=index_directory,index_fingerprint=index_fingerprint)
        if retain_engine_output:options['audit_directory']=output_dir/'engine-output'
        if require_query_exclusion:options['require_query_exclusion']=True
        if retain_engine_table:options['retain_engine_table']=True
        predicted=plannotate(query,**options)
        comparison=compare_annotations(reference,predicted,feature_type,minimum_overlap,feature_role=feature_role)
        pages=build_pages(predicted,layout='singleline',palette='aureka',coordinates=True,detail='detailed')
        if len(pages)!=1:raise ValueError('Single-line validation export did not produce exactly one figure page.')
        (output_dir/'predicted.gb').write_bytes(to_genbank(predicted))
        (output_dir/'predicted.json').write_text(json.dumps(predicted.to_dict(),indent=2))
        (output_dir/'figure.pptx').write_bytes(to_pptx(pages))
        (output_dir/'figure.svg').write_text(to_svg(pages[0]))
        report.update(status='completed',sequence_unchanged=predicted.sequence==reference.sequence,
                      predictions=len(predicted.features),figure_pages=len(pages),
                      predicted_feature_types=dict(Counter(f.type for f in predicted.features)),
                      annotation_runs=predicted.provenance.get('annotation_runs',[]),comparison=comparison,
                      artifact_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                                       for p in sorted(output_dir.iterdir()) if p.name!='report.json' and p.is_file()})
    except Exception as exc:
        report.update(status='failed',error=str(exc),error_type=type(exc).__name__);raise
    finally:
        audit=output_dir/'engine-output/process.json'
        if retain_engine_output and audit.is_file():report['engine_audit']={'manifest':'engine-output/process.json','sha256':hashlib.sha256(audit.read_bytes()).hexdigest()}
        report.update(seconds=round(monotonic()-started,3),finished_utc=datetime.now(timezone.utc).isoformat());save()
    return report
