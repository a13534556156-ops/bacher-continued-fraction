"""TV #325: reproduce selected tail checkers in memory; no source writes."""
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
s=Q(sys.argv[1]);mode=sys.argv[2] if len(sys.argv)>2 else 'all'
print(f'macro p={float(1-s):.9f}; s={s}; mode={mode}',flush=True)

def scan(delta):
    my=zipfile.ZipFile(io.BytesIO(z.read('certificate/data/mix4042.zip')))
    base=59580000000;scale=10**11
    count=zeros=bad=base_valid=0
    minimum=None;ex=None
    for name in my.namelist():
        lines=my.read(name).splitlines()
        n,N,k=map(int,lines[0].split());X=list(map(int,lines[2].split()));start=3+3*N
        for a in range(k):
            i=start+6*a
            r=int(lines[i+1].split()[0]);g=list(map(int,lines[i+2].split()))
            u=[y*scale-r*(x-base) for x,y in zip(X,g)]
            assert min(u)>=0
            if not r:continue
            base_valid+=1
            for b,(x,y,v) in enumerate(zip(X,g,u)):
                count+=1
                if not v:zeros+=1
                room=Q(v,r*scale)
                if minimum is None or room<minimum:minimum=room
                if room<delta:
                    bad+=1
                    if ex is None:ex=(name,a,b,x,y,r,room)
    print('core fixed g guard: eligible strips',base_valid,'positive-r nodes',count,
        'exact zeros',zeros,'minimum cursor',minimum,'fails shift',bad,'first fail',ex,flush=True)

class ReadOnce:
    def __init__(self,text):self.text=text
    def read_text(self,*_):return self.text
def update_file(name,s):
    source=z.read('certificate/data/'+name).decode()
    assert json.loads(source,parse_float=Q)['s']==Q('.5958')
    # Only the one JSON header s token is varied. Rows, all coefficients,
    # all proof code stays fixed. The optional reserve is adjusted below.
    import re
    new,n=re.subn(r'("s"\s*:\s*)(0?\.5958)(?![\d.])',r'\g<1>'+format(float(s),'.12f').rstrip('0'),source,count=1)
    assert n==1
    assert json.loads(new,parse_float=Q)['s']==s
    if name=='duogain124.json' and len(sys.argv)>3:
        source_res=Q(".000002")
        rr=source_res-Q(sys.argv[3])*(Q('.5958')-s)
        assert rr>0
        new,count=re.subn(r'("reserve"\s*:\s*)[-+0-9.eE]+',r'\g<1>'+format(float(rr),'.15f').rstrip('0'),new,count=1)
        assert count==1 and json.loads(new,parse_float=Q)['reserve']==rr
        K=Q("1.389")
        old=Q(".4042")*K/(K-source_res)
        now=(1-s)*K/(K-rr)
        print("rebalanced reserve",rr,"macro predicted gain if global passes",now-old,float(now-old),flush=True)
    return ReadOnce(new)

if mode in ('scan','all'):scan(Q('.5958')-s)
if mode in ('causal','all'):
    import verify_causal as c
    c.Path=lambda _:update_file('weightedgain124.json',s)
    now=time.monotonic()
    c.verify('virtual') # all original rational transfer checks
    print('causal seconds',round(time.monotonic()-now,2),flush=True)
if mode in ('duo','all'):
    import verify_duo as d
    d.Path=lambda _:update_file('duogain124.json',s)
    now=time.monotonic()
    d.elementary();d.gibbs();d.verify('virtual')
    print('duo seconds',round(time.monotonic()-now,2),flush=True)
if mode in ('joint','all'):
    import verify_joint as j
    assert s>=Q('.5957')
    now=time.monotonic()
    j.verify(Q('.5957'),Q('.03'),Q('.4589'),Q('.439'),D=-Q(1,2))
    j.verify(s,Q('.03'),Q('.4785'),Q('.315'),D=100)
    j.verify(s,Q('.03'),Q('.4669'),Q('.4256'),D=0)
    print('joint seconds',round(time.monotonic()-now,2),flush=True)
