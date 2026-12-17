// 探微 | 66A. Finite controls only; node 18+, no packages.
"use strict";
const ok=(b,msg="check failed")=>{if(!b)throw Error(msg)};
const close=(a,b)=>ok(Math.abs(a-b)<1e-9,"mismatch "+a+" "+b);
const arr=n=>Array.from({length:n},(_,i)=>i);
let cases=0,windows=0;
function wiring(r,sigma,eps){
 let state=arr(r),id=r,rows=[],reads=[],layer=0;
 function step(update){
  let i=reads.length%r;rows.push(state.slice());reads.push(state[i]);
  if(update==="new")state[i]=id++;
  if(update==="reset")state[i]=i;
 }
 for(let i=0;i<r;i++)step("new");
 for(let s=0;s<sigma.length;s++)for(let i=0;i<r;i++){
  ok(layer===s+(i>sigma[s]?1:0));if(i===sigma[s])layer++;step("new")
 }
 if(eps)for(let i=0;i<r;i++)step("new");
 for(let s=sigma.length-1;s>=0;s--)for(let i=0;i<r;i++){
  ok(layer===s+(i<=sigma[s]?1:0));if(i===sigma[s])layer--;step("new")
 }
 ok(layer===0);let end=state.slice();
 for(let b=r-1;b>=0;b--)for(let i=0;i<r;i++){
  ok(state.every((x,j)=>x===(j>b||j===b&&i>b?j:end[j])));
  step(i===b?"reset":"keep")
 }
 let n=reads.length,M=Array(id).fill(0);ok(n===r*(1+r+2*sigma.length+eps));
 ok(state.every((x,i)=>x===i));
 for(let a=0;a<n;a++){
  M[reads[a]]++;for(let j=a;j<a+r;j++)ok(rows[a][j%r]===reads[j%n]);
 }
 for(let i=0;i<id;i++)ok(M[i]===(i<r?i+1:i>=id-r?r-i%r:1));
 windows+=n;cases++
}
for(let r=2;r<=9;r++)for(let m=1;m<=6;m++){
 if(r**m>16000)continue;
 for(let num=0;num<r**m;num++)for(let e of [0,1])
  wiring(r,arr(m).map(j=>Math.floor(num/r**j)%r),e)
}
console.log({cases,windows});
// Nonregular 3-graph, uniform ordered edges. Matrices store the law of (Z,Y).
const r=3,N=5,edges=["012","013","024","034","123","134"],states=[];
for(let a of arr(N))for(let b of arr(N))for(let c of arr(N))
 if(edges.includes([a,b,c].sort().join("")))states.push([a,b,c]);
const n=states.length,pi=1/n,D=Math.log(N**r/n),J=arr(n);
const C=arr(r).map(i=>states.map(x=>J.filter(y=>x.every((v,k)=>i===k||v===states[y][k]))));
const sum=a=>a.reduce((s,t)=>s+t,0),H=a=>sum(a.map(x=>x>0?-x*Math.log(x):0));
const d=Math.log(N)-sum(C[0].map(v=>pi*Math.log(v.length)));
const zero=()=>J.map(()=>J.map(()=>0)),mass=(M,z,y,i)=>sum(C[i][y].map(x=>M[z][x]));
const mutual=M=>2*Math.log(n)-H(M.flat());
const equal=(a,b)=>J.forEach(z=>J.forEach(y=>close(a[z][y],b[z][y])));
function apply(M,i,T=null){
 let R=zero(),cost=0;
 for(let z of J)for(let y of J)if(M[z][y]>0){
  let p=T?mass(T,z,y,i):C[i][y].length;ok(p>0);
  let dist=C[i][y].map(x=>(T?T[z][x]:1)/p);
  cost+=M[z][y]*(Math.log(N)-d-H(dist));
  C[i][y].forEach((x,k)=>R[z][x]+=M[z][y]*dist[k]);
 }
 J.forEach(j=>{close(sum(R[j]),pi);close(sum(J.map(k=>R[k][j])),pi)});
 return {R,cost}
}
let M=zero();J.forEach(j=>M[j][j]=pi);
for(let i of arr(r))M=apply(M,i).R;
const m=9,mu=[M],A=[],B=[];close(mutual(M),r*d-D);
for(let s=0;s<=m;s++){
 let next=arr(r).map(i=>apply(M,i)),a=next.map(v=>mutual(M)-mutual(v.R));
 for(let i of arr(r)){
  let x=apply(M,i,M);equal(x.R,M);close(x.cost,a[i]);
  let y=apply(next[i].R,i,M);equal(y.R,M);close(y.cost,a[i]);close(next[i].cost,0);
 }
 A.push(a);let b=a.indexOf(Math.max(...a));B.push(b);M=next[b].R;mu.push(M)
}
ok(sum(A.flat())<=r*mutual(mu[0])+1e-8);
let P=0;M=mu[0];
function run(i,source,target,t){
 equal(M,mu[source]);let q=apply(M,i,t===null?null:mu[t]);
 M=q.R;equal(M,mu[target]);P+=q.cost
}
for(let s=0;s<m;s++)for(let i=0;i<r;i++)
 run(i,s+(i>B[s]?1:0),s+(i>=B[s]?1:0),i===B[s]?null:s+(i>B[s]?1:0));
for(let i of arr(r))run(i,m,m,m);
for(let s=m-1;s>=0;s--)for(let i=0;i<r;i++)
 run(i,s+(i<=B[s]?1:0),s+(i<B[s]?1:0),s+(i<B[s]?1:0));
equal(M,mu[0]);ok(P<=2*r*mutual(M)+1e-8);wiring(r,B.slice(0,m),1);
console.log({D,d,I0:mutual(M),P,maxCost:2*r*mutual(M),greedy:B.slice(0,m)});
