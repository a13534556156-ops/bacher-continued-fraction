"""TV #323: exact-rational ten-atom local checks (not the authors' global verifier)."""
import hashlib
import io
import itertools
import json
import sys
import zipfile
from fractions import Fraction as Q
from functools import lru_cache

DATA=[{"name": "plain-s01.txt", "pairs": [927, 1042], "ij": [[21, 24], [24, 46]], "x0": [49000000000, 51000000000], "offset": [-82897776, -155838865], "rows": [[[0, -130823991079, -100475930998, -201638809210], [0, -397731, -397731, -397731], [0, 0, 0, 0]], [[0, -150111547880, -73350557521, -235481373533], [0, -397731, -397731, -397731], [0, 0, 0, 0]]]}, {"name": "M-a01.txt", "pairs": [782, 806], "ij": [[22, 23], [23, 24]], "x0": [12000000000, 12500000000], "offset": [-5305667977, -4779318140], "rows": [[[0, -138952212336, -94761137367, -234182757970], [0, -1027046, -949241, -6809882], [0, 0, 0, 0]], [[0, -133664721388, -87843923388, -268994272111], [0, -1099663, -1027046, -7706630], [0, 0, 0, 0]]]}, {"name": "R1-b05.txt", "pairs": [1041, 1238], "ij": [[23, 29], [29, 49]], "x0": [58000000000, 58250000000], "offset": [-61109501, -368660078], "rows": [[[0, -134456020509, -98286651655, -199419052124], [0, -101067, -101067, -101067], [0, -1541734, -1541734, 5090497]], [[0, -146717722746, -75568950071, -234158064002], [0, -101067, -101067, -101067], [0, -1015615, -1015615, 5090497]]]}, {"name": "R2-b05.txt", "pairs": [1041, 1238], "ij": [[23, 29], [29, 49]], "x0": [58000000000, 58500000000], "offset": [-67373320, -298176702], "rows": [[[0, -134456020509, -98286651655, -199419052124], [0, -101067, -101067, -101067], [0, -1541734, -1541734, 5090497]], [[0, -146717722746, -75568950071, -234158064002], [0, -101067, -101067, -101067], [0, -1015615, -1015615, 5090497]]]}]
PROPOSED=(
    (10111244,17825188,6390709,12593117,22627686,7792786,7028518,11607852,4022900),
    (11277579,15792635,5563454,15597410,22225774,7368481,7190273,9638324,5346070),
    (10237872,17303638,5785789,13311820,22986445,7328757,6896155,10979047,5170477),
    (10237872,17303638,5785789,13311820,22986445,7328757,6896155,10979047,5170477),
)
B=Q("0.765")
SELECTED=(0,1,3,4) # Conditional indices 11,12,21,22
ARCHIVE_HASH='d63b7a6ecab39c20d0a2e7b691bac3b1b0ffc04c6edf47bb51590fe44dc2116c'

class I:
    def __init__(self,L,U=None):
        self.L=Q(L)
        self.U=Q(U if U is not None else L)
    def __add__(self, x):
        if not isinstance(x,I):x=I(x)
        return I(self.L+x.L,self.U+x.U)
    __radd__=__add__
    def __neg__(self):return I(-self.U,-self.L)
    def __sub__(self,x):return self+-x
    def __rsub__(self,x):return x+-self
    def __mul__(self,x):
        x=Q(x)
        return I(min(self.L*x,self.U*x),max(self.L*x,self.U*x))
    __rmul__=__mul__
    def __truediv__(self,x):return self*(1/Q(x))
    def max_abs(self):return max(abs(self.L),abs(self.U))

def reduced_log(x,N=32):
    assert 1<=x<=2
    t=(x-1)/(x+1)
    u=t**2; p=t; s=Q(0)
    for i in range(N):
        s+=2*p/(2*i+1);p*=u
    return I(s,s+2*p/((2*N+1)*(1-u)))

LN2=reduced_log(Q(2))
@lru_cache(None)
def log(x):
    x=Q(x)
    assert x>0
    k=0
    while x>2:x/=2;k+=1
    while x<1:x*=2;k-=1
    return reduced_log(x)+k*LN2

def ent(p):
    return -p*log(p)-(1-p)*log(1-p)

def d2(p,s):
    return p*log(p/s)+(1-p)*log((1-p)/(1-s))

def original_cost(d):
    L1,f1,w1=d["rows"][0]
    L2,f2,w2=d["rows"][1]
    S=10**11;U=10**7
    atoms=[(0,0)]+list(itertools.product(range(1,4),repeat=2))
    return tuple(
        Q(L1[u]+L2[v]+sum(d["offset"]),2*S)+Q(f1[u]*f2[v],U**2)
        +B*log(1+Q(w1[u]*w2[v],U**2)) for u,v in atoms
    )

def branch(q,sigma,c,u):
    h=ent(q);hp=log((1-q)/q)
    ans=(1-B)*h+(1-q)*B*log(sigma[u])-q*c[0]-(1-q)*c[u+1]
    deriv=(1-B)*hp-B*log(sigma[u])-c[0]+c[u+1]
    for j in SELECTED:
        s=sigma[j];m=q+(1-q)*s
        if j==u:
            ans+=(-h-log(m))/4
            deriv+=(-hp-(1-s)/m)/4
        else:
            ans+=(q*log(q/m)-(1-q)*log(1-s))/4
            deriv+=(log(q/m)+1-q*(1-s)/m+log(1-s))/4
    return ans,deriv

def real_positive():
    q0=Q(".36"); d=Q(".001")
    M=2
    assert (1-B)/min((q0-d)*(1-q0+d),(q0+d)*(1-q0-d))<M
    for entry,rv in zip(DATA,PROPOSED):
        c=original_cost(entry);sigma=tuple(Q(z,10**8) for z in rv)
        assert sum(sigma)==1
        vals=[branch(q0,sigma,c,u) for u in range(9)]
        bound=min(v.L-d*p.max_abs()-M*d*d/2 for v,p in vals)
        assert bound>Q(".001")
        # Printed decimal is rounded downward, retaining the strict certified inequality.
        printed=bound*10**8
        printed=printed.numerator//printed.denominator
        print(f'{entry["name"]} / {entry["pairs"]}: local window [0.359,0.361] lower >= {printed/10**8:.8f}')

def endpoint_negative():
    c=tuple(I(Q(x)) for x in ("-.0562","-1.2921")+("-10",)*8)
    s=(Q(1,9),)*9
    for q in (Q(1,4),Q(3,4)):
        vals=[branch(q,s,c,u)[0] for u in range(9)]
        assert min(v.L for v in vals)>Q(".0009")
    middle=branch(Q(1,2),s,c,0)[0]
    assert middle.U<Q("-.025")
    print("Endpoint trap: both q=1/4 and 3/4 exceed .0009; tracked lower-envelope at midpoint below -.025.")

def sharpness():
    e=Q(1,100)
    for q in (Q(1,4),Q(1,2),Q(3,4)):
        m=(1+q)/2
        D=(d2(m+(1-q)*e,m)+d2(m-(1-q)*e,m))/4
        E=(1-q)*d2(Q(1,2)+e,Q(1,2))
        k=1/(2*(1+q))
        assert D.L>(k-Q(".001"))*E.U and D.U<k*E.L
        print(f"q={q}: two-distinguished-atom rational perturbation within .001 of the sharp constant {k}.")

def archive_check(data):
    assert hashlib.sha256(data).hexdigest()==ARCHIVE_HASH
    z=zipfile.ZipFile(io.BytesIO(data))
    inner=zipfile.ZipFile(io.BytesIO(z.read('certificate/data/mix4042.zip')))
    assert len(inner.namelist())==100
    for sample in DATA:
        raw=inner.read(sample['name']).decode('ascii').splitlines()
        n,N,k=map(int,raw[0].split())
        assert N==n*(n-1)//2
        r=3+3*N # first strip, as selected
        offsets=list(map(int,raw[r+5].split()))
        assert list(map(int,raw[r].split()))[:2]==sample['x0']
        for p,off,rows in zip(sample['pairs'],sample['offset'],sample['rows']):
            assert offsets[p]==off
            assert [list(map(int,raw[3+3*p+j].split())) for j in range(3)]==rows
    print(f"Original certificate verified: {len(data)} bytes, pinned SHA-256, four sample entries coincide byte-for-value.")

if __name__=="__main__":
    if '--archive-stdin' in sys.argv:archive_check(sys.stdin.buffer.read())
    real_positive()
    endpoint_negative()
    sharpness()
