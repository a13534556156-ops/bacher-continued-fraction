"use strict";
// 探微 / 86.  Node, no libraries.  Bit masks use BigInt for all extended
// slots (for n=4 there are already 32 slots and one code).
function ok(x,s="bad"){if(!x)throw Error(s)}
const range=n=>Array.from({length:n},(_,i)=>i),bit=i=>1n<<BigInt(i);
const pop=x=>x?1+pop(x&(x-1n)):0;
const sum=arr=>arr.reduce((a,b)=>a+b,0);
function add(map,key,value){
 const z=(map.get(key)||0)+value;if(z===0)map.delete(key);else map.set(key,z)
}
function make(n,f){
 const aN=2**n,N=n+2*(aN-2),E=bit(N)-1n,J=bit(n)-1n,z=bit(N),all=E|z;
 const S=range(aN).slice(1,-1).map(BigInt),U=S.map((_,j)=>bit(n+2*j)),V=U.map(x=>x*2n);
 const marks=range(N).map(bit);
 const a=new Map(),base=new Map(),P=new Map(),intr=new Map();
 for(const x of [0n,E,J,all,z])a.set(x,1);
 for(const i of marks){
  for(const x of [i,E^i,all^i,z|i])a.set(x,1);
  for(const [key,x] of [[all^i,1],[E,1],[E^i,-1],[all,-1],[z,-1],[i,-1],[z|i,1]])add(intr,key,x);
 }
 add(P,E,1);add(P,J,-1);
 for(const [j,s] of S.entries()){
  for(const x of [s,s|U[j],U[j]|V[j]])a.set(x,1);
  for(const [x,k] of [[s|U[j],2],[s,-1],[V[j],1],[E,1],[U[j]|V[j],-2]])add(P,x,k)
 }
 
 function specialize(x,coeff){
  if(!x)return;
  if(x===E||pop(x)===N-1){add(base,J,coeff);return}
  if(!(x&~J)){add(base,x,coeff);return}
  for(const [j,s] of S.entries()){
   if(x===U[j]||x===(s|U[j])){if(s)add(base,s,coeff);return}
   if(x===V[j]){add(base,J,coeff);if(s)add(base,s,-coeff);return}
   if(x===(U[j]|V[j])){add(base,J,coeff);return}
  }
  throw Error("unknown support "+x)
 }
 function calc(){
   base.clear();
   for(const i of marks)specialize(i,1+sum([...a].map(([s,c])=>(s&i)?0:c)));
   for(const [s,c] of a)if(!(s&z))specialize(s,c)
 }
 calc();
 for(const [j,s] of S.entries()){
  if(s===0n||s===J)continue;
  const coeff=base.get(s)||0;
  if(coeff!==0)add(a,all^(coeff<0?U[j]:V[j]),Math.abs(coeff));
 }
 calc();ok(base.size===1&&base.has(J),"specialize");
 const d=base.get(J),s=1+sum([...a.values()]),C=s*(N+1);
 const L=sum(f.map(Math.abs)),scoreCase=n===4&&String(f)===String(scores);
 const A=scoreCase?1/3:L,M0=scoreCase?1:1+Math.floor(A*C/d),M=M0;
 const sumD=sum(marks.map(i=>1+sum([...a].map(([x,t])=>x&i?0:t))));
 const sumA=sum([...a].map(([x,t])=>!(x&z)&&x?t:0));
 const D1=sumD+sum([...a].map(([x,t])=>x&z?0:t*pop(x)));
 ok(Math.max(sumD+sumA,D1,2*s)*(scoreCase?1:L)<d*M*(scoreCase?3:1),"coefficient slack");
 const c=new Map();
 f.forEach((v,i)=>add(c,BigInt(i),v));
 for(const [x,t] of P)add(c,x,M0*t);
 const coeff=marks.map(i=>sum([...c].map(([x,t])=>(x&i)?t:0)));
 marks.forEach((i,j)=>{add(c,E,-coeff[j]);add(c,E^i,coeff[j])});
 for(const [x,t] of intr)add(c,x,M*t);
 add(c,0n,-sum([...c.values()]));
 for(const x of c.keys())ok(a.has(x),"mask not covered");
 for(const i of marks)ok(!sum([...c].map(([x,t])=>(x&i)?t:0)),"imbalance");
 const B=1+2*M+sum([...c.values()].map(x=>Math.max(0,x)));
 for(const [x,t] of c)ok(B*a.get(x)>=t&&Number.isSafeInteger(t));
 const v=16*Math.max(N,4)+10;
 const va=v+sum([...a].map(([x,t])=>t*(v-pop(x))));
 const VG=1n+BigInt(B)*BigInt(va),VF=VG-BigInt(M)*BigInt(v);
 for(const t of [d,C,M,M0,B,va,d*B])ok(Number.isSafeInteger(t),"overflow");
 function checkTable(table){
  const q=table.length;
  const rows=table.map(x=>range(n).map(j=>(x>>j)&1));
  const indices=mask=>marks.flatMap((x,i)=>(x&mask)?[i]:[]);
  const key=(r,ii)=>ii.map(i=>r[i]).join(":");
  for(const [j,mask] of S.entries()){
   const ii=indices(mask),fibre=new Map();
   for(const r of rows){
    const v=key(r,ii),pos=fibre.get(v)||0;fibre.set(v,pos+1);r.push(v,pos)
   }
   ok(new Set(fibre.values()).size===1,"not uniform");
  }
  const cache=new Map();
  function hr(mask){
    if(!cache.has(mask)){
     const ii=indices(mask),hist=new Map();for(const r of rows)add(hist,key(r,ii),1);
     ok(new Set(hist.values()).size===1,"nonuniform projection");
     const h=Math.log2(hist.size);ok(Number.isInteger(h));cache.set(mask,h)
    }return cache.get(mask)
  }
  ok(hr(E)===Math.log2(q)&&marks.every(x=>hr(E^x)===hr(E)),"not tight");
  ok(sum([...P].map(([x,t])=>t*hr(x)))===0,"penalty");
  const T=sum(marks.map(hr));
  const delta=T+sum([...a].map(([x,t])=>t*(sum(marks.map(i=>x&i?0:hr(i)))+(x&z?0:hr(x)))));
  ok(delta===d*hr(J),"delta");
  return delta
 }
 return {N,aN,s,C,d,D1,sumD,sumA,L,M0,A,M,B,v,va,VG:String(VG),VF:String(VF),scale:String(BigInt(B)*BigInt(d)),checkTable}
}
const scores=[0,-1,-1,1,0,1,1,-1,0,1,1,-1,-1,0,0,0];
for(let n=2;n<=4;n++){
 const f=n===4?scores:range(1<<n).map(i=>i===1?1:0);
 const {checkTable,...rest}=make(n,f);
 const tests=[checkTable([0,2**n-1]),checkTable(range(2**n))];
 if(n===3)tests.push(checkTable([0,3,5,6]));
 if(n===4)tests.push(checkTable([0,3,12,15]));
 console.log({n,...rest,tests})
}
// Raw per-fibre numbering does not imply joint uniformity.
const hist=new Map();
const flip=x=>x===2?2:1-x;
for(const u of range(3))for(const v of range(3)){
 const i=u===0?flip(v):v,j=v===0?flip(u):u;add(hist,i+":"+j,1);
}
ok(hist.get("1:1")===2&&hist.get("2:2")===1);
console.log("OK");
