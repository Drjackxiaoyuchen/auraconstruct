from __future__ import annotations

import argparse
import json
from pathlib import Path
import webbrowser

from .sequence_io import read_bytes
from .annotate import exact_annotate, plannotate
from .scene import build_pages, to_svg
from .pptx import to_pptx


def main():
    parser=argparse.ArgumentParser(description="DNA sequence files to editable genetic construct illustrations")
    sub=parser.add_subparsers(dest="command",required=True)
    serve=sub.add_parser("serve",help="Launch the local browser app")
    serve.add_argument("--port",type=int,default=8741)
    serve.add_argument("--no-browser",action="store_true")
    doctor=sub.add_parser('doctor',help='Check local pLannotate tools and databases')
    doctor.add_argument('--verify-databases',action='store_true',help='Read and SHA-256 verify every database file')
    validation=sub.add_parser('validate-annotation',help='Withhold source features, run pLannotate and report coordinate agreement')
    validation.add_argument('input',type=Path)
    validation.add_argument('-o','--output',type=Path,required=True,help='New private output directory; existing directories are not overwritten')
    validation.add_argument('--topology',choices=['linear','circular'])
    from .validation import COMPARISON_ROLES
    selection=validation.add_mutually_exclusive_group()
    selection.add_argument('--feature-type',help='Exact GenBank feature type; default CDS')
    selection.add_argument('--feature-role',choices=COMPARISON_ROLES,help='Compare explicit regulatory semantics across GenBank feature types; excludes label-only roles')
    validation.add_argument('--minimum-overlap',type=float,default=.9)
    validation.add_argument('--annotation-mode',choices=['default','detailed'],default='default')
    validation.add_argument('--private-index',type=Path,help='Explicit private index directory; requires --index-fingerprint')
    validation.add_argument('--index-fingerprint',help='Exact private index SHA-256; requires --private-index')
    validation.add_argument('--require-query-exclusion',action='store_true',help='Require the complete query DNA checksum in the pinned private index exclusion mask before search')
    validation.add_argument('--retain-engine-output',action='store_true',help='Retain private raw pLannotate files, logs and a checksummed process manifest')
    validation.add_argument('--retain-engine-table',action='store_true',help='Also request and retain the native CSV annotation table; implies --retain-engine-output')
    review=sub.add_parser('review-annotation',help='Compare a saved result with source annotations; does not run an annotation engine')
    review.add_argument('input',type=Path,help='Original source sequence with reference annotations')
    review.add_argument('predicted',type=Path,help='Saved result: sequence file, construct JSON or single-record project JSON')
    review.add_argument('-o','--output',type=Path,required=True,help='New private review directory; existing directories are not overwritten')
    review.add_argument('--minimum-overlap',type=float,default=.9)
    export=sub.add_parser("export",help="Export one or more sequence files")
    export.add_argument("inputs",nargs="+",type=Path)
    export.add_argument("-o","--output",type=Path,required=True)
    export.add_argument("--layout",choices=["singleline","schematic","proportional"],default="singleline")
    export.add_argument("--palette",choices=["aureka","paper","colorblind","mono"],default="aureka")
    export.add_argument("--coordinates",action="store_true")
    export.add_argument("--detail",choices=["overview","detailed"],default="detailed")
    export.add_argument("--annotate",choices=["plannotate"])
    export.add_argument('--annotation-mode',choices=['default','detailed'],default='default')
    export.add_argument("--reference",type=Path)
    export.add_argument("--topology",choices=["linear","circular"])
    lib=sub.add_parser('library',help='Manage the private local DNA reference library')
    libsub=lib.add_subparsers(dest='library_command',required=True)
    for name in ('stats','seed-demos'):
        p=libsub.add_parser(name);p.add_argument('--db',type=Path)
    ingest=libsub.add_parser('ingest');ingest.add_argument('inputs',nargs='+',type=Path)
    ingest.add_argument('--source-url',required=True);ingest.add_argument('--license',required=True,dest='license_notice')
    ingest.add_argument('--access-note',default='');ingest.add_argument('--db',type=Path)
    ref=libsub.add_parser('export');ref.add_argument('-o','--output',required=True,type=Path);ref.add_argument('--db',type=Path)
    ref.add_argument('--exclude-sequence-sha256',action='append',default=[],help='Exclude all records with this complete DNA checksum; repeat for multiple records')
    index=libsub.add_parser('build-index',help='Build a private standalone pLannotate BLAST database')
    index.add_argument('-o','--output',required=True,type=Path);index.add_argument('--db',type=Path)
    index.add_argument('--timeout',type=int,default=180)
    index.add_argument('--profile',choices=['source','parts'],default='source',help='parts excludes unspecified/context region roles; source retains them')
    index.add_argument('--exclude-sequence-sha256',action='append',default=[],help='Exclude complete DNA records before building the private reference index; repeat for multiple records')
    check_index=libsub.add_parser('index-status',help='Verify private index files and provenance')
    check_index.add_argument('directory',type=Path)
    check_index.add_argument('--check-current-library',action='store_true',help='Compare the snapshot with the current eligible library export; does not rebuild or activate it')
    check_index.add_argument('--db',type=Path,help='Library to compare when --check-current-library is requested')
    args=parser.parse_args()
    if args.command=='review-annotation':
        from .validation import review_annotation
        try:report=review_annotation(args.input,args.predicted,args.output,minimum_overlap=args.minimum_overlap)
        except (OSError,ValueError) as exc:parser.exit(2,f'Error: {exc}\n')
        print(json.dumps({'status':report['status'],'review_kind':report['review_kind'],'engine_executed':False,
                          'comparison_provenance':report.get('comparison_provenance'),
                          'report':str(args.output/'report.json'),
                          'comparisons':{key:{'assessment_available':value['assessment_available'],**value['summary']}
                                         for key,value in report['comparisons'].items()}},indent=2))
        return
    if args.command=='validate-annotation':
        from .validation import validate_annotation
        try:
            options={}
            if args.retain_engine_output:options['retain_engine_output']=True
            if args.require_query_exclusion:options['require_query_exclusion']=True
            if args.retain_engine_table:options['retain_engine_table']=True
            if args.private_index is not None or args.index_fingerprint is not None:
                options.update(index_directory=args.private_index,index_fingerprint=args.index_fingerprint)
            report=validate_annotation(args.input,args.output,topology=args.topology,
                                       feature_type=args.feature_type,
                                       minimum_overlap=args.minimum_overlap,annotation_mode=args.annotation_mode,
                                       feature_role=args.feature_role,**options)
        except (OSError,ValueError) as exc:parser.exit(2,f'Error: {exc}\n')
        print(json.dumps({'status':report['status'],'report':str(args.output/'report.json'),
                          'comparison_provenance':report.get('comparison_provenance'),
                          'predictions':report['predictions'],'assessment_available':report['comparison']['assessment_available'],
                          'engine_audit':report.get('engine_audit'),
                          'feature_type':report['comparison'].get('feature_type'),
                          'feature_role':report['comparison'].get('feature_role'),
                          'assessment_note':report['comparison']['assessment_note'],'comparison':report['comparison']['summary']},indent=2))
        return
    if args.command=='doctor':
        from .engine import status
        result=status(verify_databases=args.verify_databases)
        print(json.dumps(result,indent=2))
        if not result['ready']:parser.exit(1)
        return
    if args.command=='library':
        from . import library
        if args.library_command in ('build-index','index-status'):
            from .library_index import build_index,index_status
            try:
                if args.library_command=='build-index':
                    options={'profile':args.profile}
                    if args.exclude_sequence_sha256:options['exclude_sequence_sha256']=args.exclude_sequence_sha256
                    result=build_index(args.output,args.db,args.timeout,**options)
                else:result=index_status(args.directory,check_current=args.check_current_library,path=args.db)
            except (OSError,ValueError) as exc:parser.exit(2,f'Error: {exc}\n')
            print(json.dumps(result,indent=2))
            if not result['ready']:parser.exit(1)
            return
        if args.library_command=='stats':result=library.stats(args.db)
        elif args.library_command=='seed-demos':result=library.seed_demos(args.db)
        elif args.library_command=='export':
            try:raw,revision,snapshot=library.reference_export(args.db,exclude_sequence_sha256=args.exclude_sequence_sha256)
            except (OSError,ValueError) as exc:parser.exit(2,f'Error: {exc}\n')
            args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_bytes(raw)
            result={'output':str(args.output),'revision':revision}
            if 'selection' in snapshot:
                result.update(selection=snapshot['selection'],metadata_revision=library.metadata_revision(snapshot))
        else:
            result=[library.ingest(p.read_bytes(),p.name,source_url=args.source_url,license_notice=args.license_notice,
                                   access_note=args.access_note,path=args.db) for p in args.inputs]
        print(json.dumps(result,indent=2));return
    if args.command=="serve":
        from .server import create_app
        if not args.no_browser:
            webbrowser.open(f"http://127.0.0.1:{args.port}")
        create_app().run(host="127.0.0.1",port=args.port,debug=False)
        return
    constructs=[]
    if args.annotation_mode!='default' and not args.annotate:parser.error('--annotation-mode detailed requires --annotate plannotate')
    try:
        for path in args.inputs:
            for c in read_bytes(path.read_bytes(),path.name):
                if args.topology:
                    c.topology=args.topology
                if args.reference:
                    c=exact_annotate(c,args.reference.read_bytes(),args.reference.name)
                if args.annotate:
                    c=plannotate(c,mode=args.annotation_mode)
                constructs.append(c)
        pages=[p for c in constructs for p in build_pages(c,args.layout,args.palette,args.coordinates,detail=args.detail)]
        out=args.output
        out.parent.mkdir(parents=True,exist_ok=True)
        if out.suffix.lower()==".pptx":
            out.write_bytes(to_pptx(pages))
        elif out.suffix.lower()==".json":
            out.write_text(json.dumps({"schema_version":1,"records":[c.to_dict() for c in constructs]},indent=2))
        elif out.suffix.lower()==".svg":
            if len(pages)==1:
                out.write_text(to_svg(pages[0]))
            else:
                for i,p in enumerate(pages,1):
                    out.with_name(f"{out.stem}-{i:03}.svg").write_text(to_svg(p))
        else:
            raise ValueError("Output extension must be .pptx, .svg or .json")
        print(f"Exported {len(constructs)} constructs / {len(pages)} figure pages to {out}")
    except (ValueError,OSError) as exc:
        parser.exit(2,f"Error: {exc}\n")


if __name__=="__main__":
    main()
