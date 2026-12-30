"""Checked proof I/O. Hashes detect inconsistent files, not malicious re-signing."""
if not __debug__:
    raise RuntimeError("Assertions are required")
import sys, math, json, hashlib, re
from pathlib import Path
from flint import arb, acb

ROOT = Path(__file__).resolve().parent
BAD = re.compile(r'(?<![a-z])(?:nan|inf(?:inity)?)(?![a-z])', re.I)
INPUTS = {}
SOURCES = {}

def check(x):
    if isinstance(x, (arb, acb)):
        assert x.is_finite(), 'nonfinite ball'
    elif isinstance(x, float):
        assert math.isfinite(x), 'nonfinite floating point'
    elif isinstance(x, str):
        assert not BAD.search(x), 'nonfinite numeric string'
        if x.startswith('[') and '+/-' in x:
            assert arb(x).is_finite(), 'nonfinite interval'
    elif isinstance(x, dict):
        for t in x.values(): check(t)
    elif isinstance(x, (list, tuple)):
        for t in x: check(t)
    else:
        assert x is None or isinstance(x, int), type(x)
    return x

def _extreme(op, args, key):
    seq = args[0] if len(args)==1 else args
    def checked(x):
        check(x)
        return check(key(x)) if key else x
    return op(seq, key=checked)

def safe_max(*args, key=None): return _extreme(max, args, key)
def safe_min(*args, key=None): return _extreme(min, args, key)

def sha(p):
    with Path(p).open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()

def rel(p): return str(Path(p).resolve().relative_to(ROOT))
def raw(p): return check(json.loads(Path(p).read_bytes()))
def encoded(d): return json.dumps(check(d), indent=1, allow_nan=False, sort_keys=True)+'\n'
def register(table,name,h):
    assert table.setdefault(name,h)==h, 'inconsistent SHA-256 '+name
def sources():
    for mod in list(sys.modules.values()):
        name=getattr(mod,'__file__',None)
        if name and name.endswith('.py') and Path(name).resolve().is_relative_to(ROOT):
            key=rel(name)
            register(SOURCES,key,sha(ROOT/key))

def validate(inputs,sources0):
    for table,other in ((inputs,INPUTS),(sources0,SOURCES)):
        for name,h in table.items():
            assert rel(ROOT/name)==name and sha(ROOT/name)==h, 'SHA-256 mismatch '+name
            register(other,name,h)

def bind(p):
    p=Path(p)
    register(INPUTS,rel(p),sha(p))
    return p

def target(p):
    folder=Path(p).resolve().parent.name
    assert folder in ('b3','b4','b5','b6','b7','b8','hopf'), folder
    return 'B8_HOPF' if folder=='hopf' else folder.upper()

def load(p):
    p=Path(p)
    data=p.read_bytes()
    d=check(json.loads(data))
    h=hashlib.sha256(data).hexdigest()
    register(INPUTS,rel(p),h)
    if p.resolve().parent==ROOT/'seeds': return d
    assert d['target']==target(p), 'wrong target '+rel(p)
    receipt=p.with_suffix('.sha256')
    assert receipt.read_text()==h+'\n', 'SHA-256 mismatch '+rel(p)
    bind(receipt)
    validate(d['inputs_sha256'],d['sources_sha256'])
    if 'manifest_sha256' in d:
        manifest=p.parent/'manifest.json'
        assert sha(manifest)==d['manifest_sha256'], 'manifest SHA-256 mismatch'
        bind(manifest)
    return d.get('data',d)

def publish(p,d,certificate=False):
    p=Path(p)
    sources()
    validate(dict(INPUTS),dict(SOURCES))
    info=dict(target=target(p),inputs_sha256=dict(INPUTS),sources_sha256=dict(SOURCES))
    if not isinstance(d,dict): d={'data':d}
    d={**d,**info}
    if certificate:
        manifest=p.parent/'manifest.json'
        manifest.write_text(encoded(info))
        d['manifest_sha256']=sha(manifest)
    p.write_text(encoded(d))
    p.with_suffix('.sha256').write_text(sha(p)+'\n')
