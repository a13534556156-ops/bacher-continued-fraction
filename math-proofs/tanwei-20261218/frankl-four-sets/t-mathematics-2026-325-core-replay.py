"""TV #325: reproduce the core outer checkers in memory; no source writes."""
import hashlib,io,sys,zipfile,json,types,copy,time
import importlib.abc,importlib.util
from fractions import Fraction as Q
DATA=sys.stdin.buffer.read()
H="d63b7a6ecab39c20d0a2e7b691bac3b1b0ffc04c6edf47bb51590fe44dc2116c"
assert hashlib.sha256(DATA).hexdigest()==H
z=zipfile.ZipFile(io.BytesIO(DATA))
src={n[len('certificate/'):-3]:z.read(n).decode() for n in z.namelist() if n.endswith('.py') and n.count('/')==1}
del src["verify"] # do not run the original dispatcher or compiler
class Loader(importlib.abc.MetaPathFinder,importlib.abc.Loader):
    def find_spec(self,n,path,target=None):
        if n in src:return importlib.util.spec_from_loader(n,self,origin='pinned.zip/'+n+'.py')
    def create_module(self,spec):return None
    def exec_module(self,module):
        n=module.__name__
        module.__file__='/virtual/pinned/certificate/'+n+'.py'
        exec(compile(src[n],module.__file__,'exec'),module.__dict__)
sys.meta_path.insert(0,Loader())

from pathlib import PurePosixPath
import core,verify_swap_planes,future_check,cm_check,verify_profile
s=Q(sys.argv[1]); UNIT=10**11
assert (s*UNIT).denominator==1
k=int(s*UNIT); core.CFG['s']=s
print('core p',str(1-s),'input p-state units',k,flush=True)
mem={n[len("certificate/"):]:z.read(n).decode("ascii") for n in z.namelist() if n.startswith('certificate/data/') and n.endswith(('.dm','.cm','.json'))}
for name in ('M','R1','R2','R4','R6'):
    path=f"data/{name}.dm"
    d=json.loads(mem[path]); assert d['s']==59580000000; d['s']=k
    mem[path]=json.dumps(d)
path='data/M.cm';cdata=json.loads(mem[path])
for group in cdata:
    for row in group['profiles']:
        assert row['s']==59580000000
        row['s']=k
mem[path]=json.dumps(cdata)

class V:
    def __init__(self,p):self.p=PurePosixPath(str(p))
    def __str__(self):return str(self.p)
    def __truediv__(self,x):return V(self.p/x)
    def read_text(self,*args):return mem[str(self.p)]
    def write_text(self,v,**kw):mem[str(self.p)]=v
for mod in (core,verify_swap_planes,future_check,cm_check,verify_profile):
    mod.Path=V
core.DATA=V('data')

def alteredarchive(self):
    with zipfile.ZipFile(io.BytesIO(z.read("certificate/data/mix4042.zip"))) as f:
        names=f.namelist()
        assert len(names)==len(set(names))==100
        self.raw={n:f.read(n).decode('ascii').splitlines() for n in names}
    self.strips=json.loads(mem["data/strips.json"])
    assert set(self.strips)=={'plain',*core.LABELS}
    for fam,t in self.strips.items():
        for stem,d in t.items():
            assert d['s']==59580000000
            d['s']=k
            raw=self.raw[f'{fam}-{stem}.txt']
            T,S=raw[1].split()
            assert int(S)==59580000000
            raw[1]=f'{T} {k}'
core.Archive.__init__=alteredarchive
transfers=core.models()
tabs=core.Archive()
p,m,c=core.plain_section(tabs,'virtual')
print('core plain complete corners',c,flush=True)
target=Q(".000002")
for j in range(8):
    print('start',core.LABELS[j],flush=True)
    p,rate,n=core.section(tabs,j,'virtual',m,transfers)
    print('result',core.LABELS[j],n,float(rate),rate>=target,flush=True)
    assert rate>=target # same strict original reserve
