import hashlib,io,sys,zipfile,random,json
import numpy as np
from scipy.optimize import minimize
from scipy.special import xlogy
z=zipfile.ZipFile(io.BytesIO(sys.stdin.buffer.read()))
ins=zipfile.ZipFile(io.BytesIO(z.read('certificate/data/mix4042.zip')))
groups={}
B=.765
for name in ins.namelist():
 rows=ins.read(name).splitlines();n,N,k=map(int,rows[0].split()); end=3+3*N
 key=(n,N,tuple(rows[1:end]))
 assert len(rows)==end+6*k
 # Keep individual strip labels so winner identifies exact group data.
 g=groups.setdefault(key,[])
 for j in range(k):
  off=np.fromstring(rows[end+6*j+5].decode(), sep=' ',dtype=np.int64)
  assert len(off)==N
  g.append((name,j,off))
print('groups',len(groups),flush=True)
rng=random.Random(324)
atoms=np.array([[0,0]]+[(a,b) for a in range(1,4) for b in range(1,4)])
ix=atoms[:,0];iy=atoms[:,1];special=np.array([0,1,3,4])
ranks=[]
H=lambda z:-xlogy(z,z)-xlogy(1-z,1-z)
for key,g in groups.items():
 n,N,data=key
 L0=np.array([np.fromstring(x.decode(),sep=' ',dtype=np.int64) for x in data[2::3]])
 F=np.array([np.fromstring(x.decode(),sep=' ',dtype=np.int64) for x in data[3::3]])
 W=np.array([np.fromstring(x.decode(),sep=' ',dtype=np.int64) for x in data[4::3]])
 gid=[i for i,g0 in enumerate(zip(range(n-1),range(1,n)))][:n-1]
 cases=sorted(set(tuple(sorted((rng.randrange(N),rng.randrange(N)))) for _ in range(90)) |
              set(tuple(sorted((rng.randrange(N),rng.randrange(N)))) for _ in range(60)) |
              set((j,j) for j in rng.sample(range(N),min(30,N))))
 a,b=np.array(cases).T
 off=np.array([o[a]+o[b] for _,_,o in g]); arg=np.argmax(off,axis=0); best=off[arg,np.arange(len(a))]
 L=(L0[a][:,ix]+L0[b][:,iy]+best[:,None])/(2*10**11)
 score=F[a][:,ix]*F[b][:,iy]/10**14
 overlap=W[a][:,ix]*W[b][:,iy]/10**14
 C=L+score+B*np.log1p(overlap)
 q=np.array([.08,.13,.18,.23,.28,.33,.38,.43,.48,.53,.58,.63,.68,.73,.78,.83,.88,.93])[None,:,None]
 c=C[:,None,1:]
 e=np.exp(c/B)
 p=np.broadcast_to(e/e.sum(axis=2,keepdims=True),(len(a),q.shape[1],9)).copy()
 for it in range(30):
  u=q+(1-q)*p[:,:,special]
  ee=np.broadcast_to(e,p.shape).copy()
  ee[:,:,special]*=(u/np.maximum(1e-15,1-u))**(1/(4*B))
  p=(p+ee/ee.sum(axis=2,keepdims=True))/2
 u=q+(1-q)*p[:,:,special]
 ff=H(u).sum(axis=2)/4-B*(H(q[:,:,0])-(1-q[:,:,0])*xlogy(p,p).sum(axis=2))-q[:,:,0]*C[:,None,0]-(1-q[:,:,0])*(p*c).sum(axis=2)
 qi=np.argmin(ff,axis=1)
 for k in np.argsort(np.min(ff,axis=1))[:4]:
  i,j=cases[k]; name,strip,_=g[arg[k]]
  ranks.append((float(ff[k,qi[k]]),name, int(strip),i,j, int(best[k]),C[k].tolist(),
       [v[[i,j]].tolist() for v in (L0,F,W)], float(q[0,qi[k],0]),p[k,qi[k],:].tolist(),[x[0] for x in g]))
for rank in sorted(ranks)[:24]:
 val,name,strip,i,j,off,c,mat,q0,p0,gg=rank
 c=np.array(c)
 def fun(t):
  q=float(t[0]); ls=np.r_[t[1:],0];ee=np.exp(ls-max(ls));p=ee/sum(ee)
  u=q+(1-q)*p[special]; r0=np.r_[q,(1-q)*p]
  return H(u).sum()/4+B*xlogy(r0,r0).sum()-np.dot(r0,c)
 init=np.r_[q0,np.log(np.array(p0[:-1])/p0[-1])]
 op=minimize(fun,init,method='L-BFGS-B',bounds=[(.0001,.9999)]+[(-45,45)]*8,options={'ftol':1e-15,'gtol':1e-9,'maxiter':300})
 q=op.x[0];ls=np.r_[op.x[1:],0];e=np.exp(ls-max(ls));p=e/sum(e)
 print(json.dumps({'screen':val,'opt':op.fun,'q':q,'p':p.tolist(),'winner':name,'strip':strip,'pair':[i,j],'offset':off,'mat':mat,'groupsheets':list(dict.fromkeys(gg))}))
