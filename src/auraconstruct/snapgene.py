"""Carry native feature directionality through the public Biopython reader."""
import base64
import hashlib
import json
from xml.dom.minidom import parseString
from xml.parsers.expat import ExpatError

POLICY='native-snapgene-directionality-v1'
NATIVE_QUALIFIER='ac_snapgene_native'


def prepare_native(data):
    """Tag each feature in a private buffer; source bytes/coordinates stay intact."""
    packets=[];documents=[];names=set();offset=0
    try:
        while offset<len(data):
            if len(data)-offset<5:raise ValueError('Truncated SnapGene packet header.')
            tag=data[offset];size=int.from_bytes(data[offset+1:offset+5],'big');end=offset+5+size
            if end>len(data):raise ValueError('Truncated SnapGene packet payload.')
            payload=data[offset+5:end];document=None
            if tag==10:
                try:document=parseString(payload.decode('utf-8'))
                except ExpatError as exc:raise ValueError('Malformed SnapGene Features XML.') from exc
                documents.append(document)
                names.update(q.getAttribute('name') for q in document.getElementsByTagName('Q'))
            packets.append((tag,payload,document));offset=end
        key='_ac_sg_native'
        while key in names:key+='_'  # Never overwrite a source qualifier.
        digest=hashlib.sha256(data).hexdigest();metadata={};tags=[];output=[]
        for tag,payload,document in packets:
            if document is not None:
                for feature in document.getElementsByTagName('Feature'):
                    value={'v':1,'feature_index':len(tags)+1,'raw_sha256':digest,
                           'directionality':feature.getAttribute('directionality') if feature.hasAttribute('directionality') else None}
                    encoded=base64.b64encode(json.dumps(value,separators=(',',':')).encode()).decode()
                    qualifier=document.createElement('Q');qualifier.setAttribute('name',key)
                    item=document.createElement('V');item.setAttribute('text',encoded)
                    qualifier.appendChild(item);feature.appendChild(qualifier)
                    metadata[encoded]=value;tags.append(encoded)
                payload=document.toxml(encoding='utf-8')
            output.append(bytes([tag])+len(payload).to_bytes(4,'big')+payload)
        return b''.join(output),dict(key=key,metadata=metadata,tags=tags,raw_sha256=digest)
    finally:
        for document in documents:document.unlink()


def verify_native_tags(records,context):
    """Refuse ambiguous/lost tags instead of guessing by label or coordinates."""
    actual=[f.qualifiers[context['key']] for r in records for f in r.features if context['key'] in f.qualifiers]
    if actual!=[[tag] for tag in context['tags']]:
        raise ValueError('Cannot associate native SnapGene directionality with parsed features safely.')
