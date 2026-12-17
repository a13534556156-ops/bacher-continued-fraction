// 探微 | Lee 6.3, finite exact controls of the per-point bound. Run with node, no dependencies.
"use strict";
const assert=x=>{if(!x)throw Error("control failed")}, prod=a=>a.reduce((x,y)=>x*y,1);
const perm=a=>a.length?a.flatMap(x=>perm(a.filter(y=>y!==x)).map(w=>[x,...w])):[[]];
function budget(F,seq){
 let B=1,Q=[],full=1,delta=1;
 for(let j=0;j<seq.length;j++){
  let h=seq[j],V=new Set(F.map(e=>e>>h&1)),qs=[]; full*=V.size;
  for(let x of V){
   const row=F.filter(e=>(e>>h&1)===x);
   if(j>0&&j<seq.length-1)delta=Math.max(delta,row.length);
   let q=1;for(let i=0;i<j;i++)q+=(new Set(row.map(e=>e>>seq[i]&1)).size-1)*Q[i];
   qs.push(q)
  }
  Q.push(Math.max(...qs));B+=qs.reduce((x,y)=>x+y,0)-Q[j];
 }
 let f=1;for(let i=0;i<seq.length-1;i++)f+=(seq.length-1-i)*delta**i;
 assert(F.length<=B&&B<=f*F.length); if(F.length===full)assert(B===full);
 return B
}
function hom(F,r,N,edges){
 // Every colour has two vertices here; unused ones remain as isolated vertices.
 let count=0,lab=Array(2*r).fill(0),rows=Array.from({length:2*r},()=>[]);
 for(let e of F){
  let row=Array.from({length:r},(_,i)=>2*i+(e>>i&1));
  rows[row[r-1]].push(row)
 }
 function go(j){
  if(j===2*r){count++;return}
  for(let x=0;x<N;x++){
   lab[j]=x;let ok=true;
   for(let row of rows[j]){
    let s=0;for(let i of row)s|=1<<lab[i];
    if(!edges.has(s)){ok=false;break}
   }
   if(ok)go(j+1)
  }
 }
 go(0);return count
}
let budgets=0,checks=0;
for(const r of [2,3,4]){
 let ps=perm(Array.from({length:r},(_,i)=>i)),N=4;
 let universe=Array.from({length:1<<N},(_,x)=>x).filter(x=>x.toString(2).split("1").length===r+1);
 for(let m=1;m<(1<<(1<<r));m++){
  let F=Array.from({length:1<<r},(_,x)=>x).filter(e=>m>>e&1);
  let b=Math.min(...ps.map(seq=>budget(F,seq)));budgets+=ps.length;
  if(r===4&&m%97!==0&&m!==65535)continue;
  for(let k=1;k<(1<<universe.length);k++){
   let edges=new Set(universe.filter((_,i)=>k>>i&1));
   let a=BigInt(hom(F,r,N,edges)),p=BigInt(ps.length*edges.size);
   assert(a*BigInt(N)**BigInt(r*b)>=p**BigInt(b)*BigInt(N)**BigInt(2*r));checks++
  }
 }
}
console.log({budgets,checks})
