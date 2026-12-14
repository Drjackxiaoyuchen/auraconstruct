"""Read-only feature evidence and geometric overlaps, without biological inference."""
from copy import deepcopy
from .sequence_io import FUZZY_BOUNDS,UNKNOWN_STRANDS


def _location(feature):
    strands=feature.segment_strands or [feature.strand]*len(feature.segments)
    names={1:'Forward (+1)',-1:'Reverse (-1)',0:'Unknown (0)'}
    markers=[]
    if UNKNOWN_STRANDS in feature.qualifiers:
        markers.append('Strand uncertainty metadata is present. Its presence alone does not validate it; review import warnings and the original source.')
    if FUZZY_BOUNDS in feature.qualifiers:
        markers.append('Boundary uncertainty metadata is present. Its presence alone does not validate it; review import warnings and the original source.')
    boundary=('Uncertain boundaries; integer bounds are used for drawing.' if feature.fuzzy else
              'Boundary uncertainty metadata requires review.' if FUZZY_BOUNDS in feature.qualifiers else
              'No boundary uncertainty recorded; boundaries remain unverified.')
    return {'coordinate_system':'1-based inclusive; segments in recorded order',
            'model_coordinate_system':'0-based half-open',
            'model_segments':deepcopy(feature.segments),
            'segments':[{'start':a+1,'end':b,'strand':s,'strand_label':names[s]}
                        for (a,b),s in zip(feature.segments,strands)],
            'strand':feature.strand,'strand_label':names[feature.strand],
            'all_strands_known_and_consistent':feature.strand in (-1,1) and all(s==feature.strand for s in strands),
            'fuzzy':feature.fuzzy,'boundary_status':boundary,'metadata_notes':markers}


def _intervals(feature):
    result=[]
    for a,b in sorted(feature.segments):
        if result and a<=result[-1][1]:result[-1][1]=max(b,result[-1][1])
        else:result.append([a,b])
    return result


def feature_review(construct,feature_id):
    feature=next((f for f in construct.features if f.id==feature_id),None)
    if feature is None:raise ValueError('The selected feature is no longer present.')
    intervals=_intervals(feature);length=sum(b-a for a,b in intervals)
    overlaps=[]
    for other in construct.features:
        if other.id==feature.id:continue
        spans=_intervals(other);other_length=sum(b-a for a,b in spans)
        shared=sum(max(0,min(b,d)-max(a,c)) for a,b in intervals for c,d in spans)
        if not shared:continue
        relation=('same span' if shared==length==other_length else
                  'within' if shared==length else 'contains' if shared==other_length else 'partial overlap')
        overlaps.append({'id':other.id,'label':other.label,'type':other.type,'source':other.source,
                         'visible':other.visible,'relation':relation,'shared_bp':shared})
    raw=feature.qualifiers.get('fragment')
    flags=raw if isinstance(raw,list) else [raw]
    # Only explicit, consistent boolean strings have meaning here. Missing, empty,
    # conflicting or unfamiliar qualifiers never establish a complete feature.
    normalized=[v.strip().lower() if isinstance(v,str) else None for v in flags]
    fragment=('Fragment reported' if normalized and all(v=='true' for v in normalized) else
              'Fragment not reported by this flag; completeness unverified' if normalized and all(v=='false' for v in normalized) else
              'Fragment status not recorded' if raw is None else 'Fragment flag unrecognized or conflicting')
    return {'id':feature.id,'label':feature.label,'type':feature.type,'source':feature.source,
            'visible':feature.visible,
            'role':feature.role,'role_source':feature.role_source,'fragment_status':fragment,
            'location':_location(feature),
            'qualifiers':deepcopy(feature.qualifiers),'overlaps':overlaps,
            'note':'Overlaps compare occupied sequence intervals on either strand, including hidden features. '
                   'They do not establish biological relationships. Qualifier values are source or engine claims; '
                   'scores retain their original units and are not measures of biological function.'}
