"use strict";
// 探微 / 83. Run with node; no dependencies or floating-point entropy tests.
// We build both graphs and the witness; we count by the rooted fibre formula,
// NOT by enumerating all maps into a 319-vertex target.
function ok(v,s="check failed"){if(!v)throw Error(s)}
const R0=[[1,2],[0,3],[1,3],[2,3],[0,4],[2,4],[2,5],[3,5],[4,5],[0,6],[2,6],[4,6],[0,7],[1,7],[3,7]];
const seq=n=>Array.from({length:n},(_,i)=>i);
const adj=seq(8).map(()=>Array(8).fill(false));
for(const [i,j] of R0) adj[i][j]=adj[j][i]=true;
let endos=[];
function rec(f){
 const i=f.length;
 if(i===8){endos.push(f);return}
 for(let v=0;v<8;v++)if(f.every((w,u)=>!adj[i][u]||adj[v][w]))rec(f.concat(v));
}
rec([]);
ok(JSON.stringify(endos)==="[[0,1,2,3,4,5,6,7]]");
ok(adj.every(row=>row.filter(Boolean).length<7));
const R=R0.concat(seq(8).map(i=>[i,8]));
function chain(m,base){
 const E=[],x=[];
 for(let i=0;i<m;i++){
   const t=[base+i,base+i+1,...seq(7).map(j=>base+(m+1)+7*i+j)];
   x.push(t[8]);for(const [a,b] of R) E.push([t[a],t[b]]);
 }
 return {E,x,v:8*m+1}
}
function template(m,n,k){
 const A=chain(m,0),B=chain(m+1,A.v),E=A.E.concat(B.E);
 for(let i=0;i<A.v;i++)for(let j=0;j<B.v;j++)E.push([i,A.v+j]);
 return {v:A.v+B.v,E,marks:A.x.slice(0,n),code:A.v,roots:seq(k).map(i=>A.v+1+i)}
}
function graph(){
 const edges=new Set();
 return {n:0,edges,vertex(){return this.n++},edge(a,b){
   ok(a!==b);if(a>b)[a,b]=[b,a];edges.add(a+","+b)
 }}
}
function glue(Q,groups){
 let G=graph(),roots=Q.roots.map(()=>G.vertex());
 function copy(base,mask){
   let f=Array(Q.v);
   Q.roots.forEach((u,i)=>f[u]=roots[i]);
   if(base)Q.marks.forEach((u,i)=>{if(mask>>i&1)f[u]=base[u]});
   for(let i=0;i<Q.v;i++)if(f[i]===undefined)f[i]=G.vertex();
   for(let [v,w] of Q.E)G.edge(f[v],f[w]);
   return f
 }
 for(let a of groups){
   const base=copy(null,0);
   a.forEach((x,S)=>{for(let j=0;j<x;j++)copy(base,S)})
 }
 return [G.n,G.edges.size];
}
function buildHost(Q,rows){
 let H=graph(),fib=seq(Q.v).map(()=>[]);
 Q.marks.forEach((u,i)=>{for(let x of new Set(rows.map(r=>r[i])))fib[u].push([H.vertex(),x])});
 for(let r of rows)fib[Q.code].push([H.vertex(),r]);
 for(let u=0;u<Q.v;u++)if(fib[u].length===0)fib[u].push([H.vertex(),null]);
 for(let [v,w] of Q.E){
  if(v===Q.code)[v,w]=[w,v];
  let i=Q.marks.indexOf(v);
  for(let [a,x] of fib[v])for(let [b,y] of fib[w])
   if(w!==Q.code||i<0||y[i]===x)H.edge(a,b);
 }
 return [H.n,H.edges.size]
}
function data(n,pos,neg){
 const b=Array(1<<n).fill(0);for(let S of pos)b[S]--;for(let S of neg)b[S]++;
 b[0]-=b.reduce((x,y)=>x+y);
 for(let i=0;i<n;i++)ok(!b.reduce((s,c,S)=>s+((S>>i&1)?c:0),0));
 const B=b.reduce((s,x)=>s+Math.max(-x,0),0),a=b.map(x=>Number(x<0));
 const beta=a.map((x,S)=>(1+B)*x+b[S]);
 ok(beta.every(x=>x>=0));
 return {a,B,b,beta,F:[beta,...seq(B).map(()=>[])],G:seq(1+B).map(()=>a)}
}
function same(u,v,S){return u.every((x,i)=>!(S>>i&1)||x===v[i])}
function counts(rows,{a,beta,B}){
 const all=rows.map(r=>a.map((_,S)=>BigInt(rows.filter(q=>same(r,q,S)).length)));
 const Z=p=>all.reduce((t,N)=>t+p.reduce((w,x,S)=>w*N[S]**BigInt(x),1n),0n);
 const lhs=Z(beta)*BigInt(rows.length)**BigInt(B),rhs=Z(a)**BigInt(B+1);
 return {lhs,rhs}
}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
const mi=data(2,[1,2],[3]);
for(let t=1;t<256;t++){
 const rows=seq(8).filter(i=>t>>i&1).map(i=>[i&1,i>>1&1]);
 const {lhs,rhs}=counts(rows,mi);ok(lhs>=rhs);
}
const Ingleton=data(4,[5,6,9,10,3],[7,11,12,1,2]),rows=[];
const pop=x=>x?1+pop(x&x-1):0;
for(let C=0;C<64;C++)for(let D=0;D<64;D++)
 if(pop(C)===3&&pop(D)===3&&pop(C&D)===2)rows.push([C|D,C&D,C,D]);
ok(rows.length===180);
const profile=seq(16).map(S=>new Set(rows.map(r=>r.filter((_,j)=>S>>j&1).join(","))).size);
for(let r of rows)for(let S=0;S<16;S++)ok(rows.filter(q=>same(r,q,S)).length*profile[S]===180);
const {lhs,rhs}=counts(rows,Ingleton),g=gcd(lhs,rhs),ratio=(lhs/g)+"/"+(rhs/g);
ok(ratio==="8/9");
console.log({R0:endos,mutualInfoTests:255,profile,ratio});
for(let k of [1,3,4]){
 const Q=template(4,4,k),F=glue(Q,Ingleton.F),G=glue(Q,Ingleton.G),host=buildHost(Q,rows);
 ok(F.join()===G.join()&&Q.v===74&&Q.E.length===1560&&host[0]===319);
 if(k===1)ok(F.join()==="2569,56100");
 console.log({k,F,G,host})
}