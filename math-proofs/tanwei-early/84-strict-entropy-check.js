"use strict";
// 探微 / 84 section tests. Run with node; no third-party libraries.
// All inequalities below are exact integer comparisons, not log floats.
const seq=n=>Array.from({length:n},(_,i)=>i);
const pop=x=>x?1+pop(x&(x-1)):0;
const sum=x=>x.reduce((a,b)=>a+b,0);
const check=(v,note="check failed")=>{if(!v)throw Error(note)};
const dot=(x,y)=>sum(x.map((c,i)=>c*y[i]));
function matroidU(n,r){
 const L=Array(1<<n).fill(0),rank=seq(1<<n).map(s=>Math.min(r,pop(s)));
 for(let S=0;S<L.length;S++)for(let i=1;i<L.length;i*=2)if(!(S&i)){
  if(rank[S|i]===rank[S]){L[S|i]++;L[S]--}
  else {L[i]++;L[S]++;L[S|i]--}
 }
 check(dot(L,rank)===0);return L
}
function transfer(L){
 const z=L.length,I=z-1,n=Math.log2(z),c=L.concat(Array(z).fill(0)),weights=[];
 for(let i=1;i<z;i*=2){
  const w=sum(L.map((x,S)=>(S&i)?x:0));check(w>=1);
  weights.push(w);
  c[I]-=w;c[I^i]+=w;
  c[(I^i)|z]++;c[I]++;c[I^i]--;c[I|z]--;
  c[z]--;c[i]--;c[i|z]++;
 }
 c[0]-=sum(c);check(sum(c)===0);
 for(let i=1;i<=z;i*=2)check(!sum(c.map((x,S)=>(S&i)?x:0)));
 const D0=1+sum(c.map(x=>Math.max(0,x))),a=c.map(x=>+(x>0)),beta=c.map((x,S)=>(D0+1)*a[S]-x);
 check(beta.every(x=>x>=0));
 check((D0+1)*sum(a)===sum(beta));
 return {n,c,a,beta,D0,z,I,weights}
}
const M=transfer(matroidU(2,1)),H=transfer([0,0,0,1]);
// Ω ⊆ {0,1}^3 × {(0,1),(1,0)}, with 5 free binary coordinates.
// A row over a fixed (X1,X2,Z) occurs 0,1,2 times. Weight=2 when
// the multiplicity is 1, recording the two possible allowed pairs.
let seen=0,patterns=0;
for(let u=1;u<3**8;u++){
 const f=seq(8).map(i=>Math.floor(u/(3**i))%3);
 seen+=2**f.filter(x=>x===1).length;patterns++;
 const size=BigInt(sum(f));
 const fibres=f.map((_,i)=>seq(8).map(S=>BigInt(sum(f.map((x,j)=>((i^j)&S)?0:x)))));
 const Z=d=>f.reduce((t,x,i)=>x===0?t:t+d.reduce((a,c,S)=>a*fibres[i][S]**BigInt(c),BigInt(x)),0n);
 for(let data of [M,H]){
  const {beta,a,D0}=data;
  const A=32n*Z(beta)*size**BigInt(D0-1),B=Z(a)**BigInt(D0+1);
  check(A>=2n*B,"unused edge");
  if(data===H)check(A*A*size>=32n*B*B,"uniform D* gap");
 }
}
check(patterns===6560&&seen===65535);
console.log({patterns,nonemptyRootDomains:seen});
// Exact type witnesses: repeat independent copies of a uniform binary
// linear law, written as (one-dimensional) table rows below. q_i divides q.
function witness(name,L,rows){
 const {n,z,I,beta,a,D0,weights}=transfer(L);
 const v=74,k=1;
 check(n<=4&&rows.every(row=>row.length===n));
 const ranks=seq(z).map(S=>{
  const keys=rows.map(row=>row.filter((_,i)=>S>>i&1).join(","));
  const m=new Set(keys).size;
  check(keys.every(x=>keys.filter(y=>x===y).length*m===rows.length));
  const h=Math.log2(m);check(Number.isInteger(h));return h;
 });
 const r=ranks[I],hs=seq(n).map(i=>ranks[1<<i]),om=v*r-sum(hs);
 const sys=seq(2*z).map(S=>(S&z?r:ranks[S])+sum(hs.map((h,i)=>S>>i&1?r-h:0)));
 const Zsl=d=>om+dot(d,sys.map(x=>om-x));
 const V=d=>v+dot(d,sys.map((_,S)=>v-pop(S)));
 const VF=k+V(beta)+(D0-1)*v,VG=k+(D0+1)*V(a);
 const slF=Zsl(beta)+(D0-1)*om-(VF-k)*r;
 const slG=(D0+1)*Zsl(a)-(VG-k)*r;
 const margin=dot(L,ranks)-sum(weights.map((w,i)=>(w-1)*(r-ranks[I^(1<<i)])));
 check(VG-VF===v&&slF-slG===margin&&slG<=-sum(hs));
 // For d independent copies t_F=v^(-VF) 2^(slF*d), and analogously for G.
 console.log({name,weights,VF,VG,slF,slG,margin});
 return {margin,v};
}
const xor=[[0,0,0],[0,1,1],[1,0,1],[1,1,0]],same=[[0,0],[1,1]];
check(witness("U(2,3)",matroidU(3,2),xor).margin===0);
check(witness("U(1,2)",matroidU(2,1),same).margin===0);
check(witness("joint entropy",[0,0,0,1],same).margin===1);
const fail=witness("negative interaction",[0,-2,-2,3],same);
check(fail.margin===-1&&BigInt(fail.v)**BigInt(fail.v)<2n**500n);
console.log("OK");