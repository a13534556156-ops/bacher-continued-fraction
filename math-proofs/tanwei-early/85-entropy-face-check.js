"use strict";
// 探微 / 85. node, no packages. Finite stress checks, not a general proof.
// Toy centre: X1,X2,Z,old root U ∈ {0,1}; the fresh root has exactly
// the same allowed set as U, conditional on the three other coordinates.
// No separate unused edge here, so the tested statements exclude that slack.
const log=Math.log, exp=Math.exp,ln2=log(2),S=n=>Array.from({length:n},(_,i)=>i);
const sum=a=>a.reduce((s,x)=>s+x,0),dot=(a,b)=>sum(a.map((x,i)=>x*b[i]));
const PC=x=>x?1+PC(x&x-1):0;
const H=p=>-sum(p.map(x=>x===0?0:x*log(x)));
const lse=a=>{const m=Math.max(...a);return m===-Infinity?m:m+log(sum(a.map(x=>exp(x-m))))};
function check(x,msg){if(!x)throw Error(msg)}
const ge=(x,y,msg)=>check(x-y>-1e-8,msg+":"+x+"<"+y);
const eq=(x,y,msg)=>check(Math.abs(x-y)<1e-8,msg+":"+x+"!="+y);
const n=2,marks=S(8),sizes=marks.map(i=>4-PC(i)),s=9,M=3,A=1/13;
const fv=[1,-1],base=[0,1,1,-1,0,0,0,0]; // h1 tightened = I(X1;X2)
const coeff=fv.map(sign=>{
 const c=base.map(x=>x*sign);
 for(const i of [1,2]){
  c[7^i]+=M;c[3]+=M;c[3^i]-=M;c[7]-=M;
  c[4]-=M;c[i]-=M;c[4|i]+=M;
 }
 c[0]-=sum(c);
 for(const i of [1,2,4])check(!sum(c.map((x,j)=>i&j?x:0)),"balance");
 return c
});
const B=1+2*M+Math.max(...coeff.map(c=>sum(c.map(x=>Math.max(x,0)))));
const beta=coeff.map(c=>c.map(x=>B-x)),G0=S(8).map(()=>1);
const graph=(d,rows)=>lse(rows.map(r=>dot(d,r.g)))-(4+dot(d,sizes))*ln2;
let roots=0,resamples=0,skews=0,adhesions=0,minNu=0,sharp=0;
for(let q=1;q<=65535;q++){
 const types=marks.map(i=>(q>>(2*i))&3);
 const dom=[0,1].map(r=>{
  const rows=[];
  marks.forEach(i=>{if(types[i]>>r&1)for(let u=0;u<2;u++)
    if(types[i]>>u&1) rows.push({i,u})});
  if(!rows.length)return null;
  for(const t of rows)t.g=marks.map(j=>log(rows.filter(x=>!((x.i^t.i)&j)).length));
  const la=graph(G0,rows),l0=log(rows.length)-4*ln2;
  const f=beta.map(d=>graph(d,rows)+(B-1-M)*l0);
  const lz=lse(rows.map(x=>sum(x.g)));
  const p=rows.map(x=>exp(sum(x.g)-lz)),e=fn=>sum(p.map((w,i)=>w*fn(rows[i])));
  const h=marks.map(j=>{let v=marks.map(()=>0);rows.forEach((t,i)=>v[t.i&j]+=p[i]);return H(v)});
  const I=h[1]+h[2]-h[3];
  const D=log(rows.length)-H(p),K=h[6]+h[3]-h[2]-h[7]+h[5]+h[3]-h[1]-h[7];
  const R=4*ln2-H(p)-(h[1]+h[4]-h[5])-(h[2]+h[4]-h[6]);
  const E=K+R+D;
  for(const u of [D,K,R])ge(u,0,"nonnegative");
  const Del=13*I;
  ge(s*n*E,Math.abs(-la-Del),"local calibration");
  for(let j=0;j<2;j++)ge(f[j]-B*la,fv[j]*I+M*E,"tilted margin");
  return {rows,p,e,la,f,D,K,R,E,I};
 });
 const valid=dom.filter(Boolean),logP=lse(valid.map(d=>d.la))-ln2;
 const logG=lse(valid.map(d=>B*d.la))-ln2;
 const nu=valid.map(d=>exp(B*d.la-logG-ln2));
 minNu=Math.min(minNu,...valid.map(d=>B*d.la-logG-ln2));
 const KL=ln2-H(nu),lbar=-dot(nu,valid.map(d=>d.la)),Ebar=dot(nu,valid.map(d=>d.E));
 eq(-logG,B*lbar+KL,"global denominator");
 if(KL>1e-5)skews++;
 for(const d of valid){
  roots++;
  const cond=(t,r)=>((types[t.i]>>r)&1)/PC(types[t.i]);
  const qroot=[0,1].map(r=>d.e(t=>cond(t,r)));
  if(qroot.every(x=>x>1e-7))resamples++;
  const Inew=H(qroot)-d.e(t=>log(PC(types[t.i])));
  ge(d.R,ln2-H(qroot)+Inew,"root KL and MI");
  for(const j of marks){
   const newg=d.e(t=>sum([0,1].map(r=>{
    if(cond(t,r)===0)return 0;
    const t2=dom[r].rows.find(x=>x.i===t.i&&x.u===t.u);
    check(t2,"simultaneous support");return cond(t,r)*t2.g[j]
   })));
   ge(newg,d.e(t=>t.g[j])-d.D-Inew,"entropy of branch")
  }
  ge(logP,d.la-s*d.R-(s-1)*d.D,"root resample bound");
 }
 ge(s*(n+1)*Ebar,Math.abs(-logG/B-13*dot(nu,valid.map(d=>d.I))),"two-sided calibration");
 for(let [p1,p2] of [[1,0],[0,1],[1,1],[3,2],[2,4]]){
  const L=lse(valid.map(d=>p1*d.f[0]+p2*d.f[1]))-ln2;
  const pred=p1+p2-(p1-p2)/(13*B);
  ge(pred*(-logG)+L,(p1+p2)*(M-s*(n+1)*A)*Ebar,"full joint bound");
  if(Math.abs(pred*(-logG)+L)<1e-8)sharp++;
  adhesions++
 }
}
console.log({B,domains:65535,roots,resamples,skews,adhesions,sharp,minLogNu:minNu});
// The n=3 exact reverse: normalized signatures r_U, U_{2,3} on binary rows.
// Integer type slopes; root probabilities v^{-k} contribute constants only.
const forms=[[1,0,0],[0,1,0],[0,0,1],[-1,-1,-1]];
for(const rows of [[0,3],[0,5],[0,6],[0,7],[0,3,5,6]]){
 const rank=S(8).map(mask=>Math.log2(new Set(rows.map(x=>x&mask)).size));
 const singles=[1,2,4].map(i=>rank[i]),T=sum(singles),Del=9*T+sum(rank);
 check(Del===10*T+4*rank[7]&&3*Del>=34*T,"tight Δ");
 const r=rank[7],v=74,om=v*r-T;
 const lams=S(16).map(j=>{
   const observed=(j&8?r:rank[j])+sum(singles.map((h,i)=>j>>i&1?r-h:0));
   return r*(v-PC(j))-(om-observed)
 });
 check(Del===T+sum(lams),"joint type sum");
 console.log({rows,Del,values:forms.map(f=>dot(f,singles))})
}
console.log("OK");