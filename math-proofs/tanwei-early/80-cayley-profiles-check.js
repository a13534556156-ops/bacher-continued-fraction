"use strict";
// #80. Count the coefficient of the product of all distinct edge variables after multiplying by q^7.
// Triangle and 6-cycle congruences suffice: their omitted edges make a spanning tree.
function perm(a){return a.length?a.flatMap(v=>perm(a.filter(x=>x!==v)).map(z=>[v,...z])):[[]]}
const mod=x=>(x%3+3)%3;
const A3=perm([0,1,2]),A4=perm([0,1,2,3]);
function graph(j){
 const E=Array.from({length:6},(_,i)=>[i,(i+1)%6]);
 E.push([0,6],[6,1],[j,7],[7,j+1]);
 const T=[[0,6,7],[j,8,9]],D=[1,2,3,4,5].filter(x=>x!==j);
 return {E,T,D}
}
function coefficient(src,tgt){
 let count=0,binary=0;const g=graph(src),h=graph(tgt);
 function check(edges){
  const x=Array(8).fill(0),z=Array(64).fill(0);
  function wedge(i,j,t){if(i!==j)z[Math.min(i,j)*8+Math.max(i,j)]+=i<j?t:-t}
  for(let v of edges){
   let [i,j]=h.E[Math.abs(v)-1];if(v<0)[i,j]=[j,i];
   wedge(i,j,-1);
   for(let k=0;k<8;k++)if(x[k]){wedge(k,j,x[k]);wedge(k,i,-x[k])}
   x[i]--;x[j]++;
  }
  return x.some(x=>mod(x))?0:z.some(x=>mod(x))?1:2
 }
 for(let sw of [0,1])for(let p of A3)for(let q of A3)for(let r of A4){
  let f=Array(10);g.T.forEach((t,i)=>t.forEach((e,j)=>{f[e]=h.T[sw^i][(i?q:p)[j]]+1}));
  g.D.forEach((e,i)=>{f[e]=h.D[r[i]]+1});
  // The six base edges are the unique 6-cycle. The abelian circulation must take it
  // to that unique 6-cycle. Remaining edges are disjoint triangle detours.
  if(f[0]>6||f[src]>6)continue;
  // Each image triangle must have its three edges oriented consistently; fixing its first
  // orientation determines both other orientations in the abelian projection.
  for(let m=0;m<64;m++){
   let a=f.slice();
   for(let i=0;i<6;i++)if(m>>i&1)a[i]=-a[i];
   let valid=2;
   for(let [e,i,j] of g.T){
    let vals=[];
    for(let x of [1,-1])for(let y of [1,-1]){
     let c=check([-a[e],x*f[i],y*f[j]]);
     if(c)vals.push(c)
    }
    if(vals.length!==1)throw Error("triangle");
    valid=Math.min(valid,vals[0])
   }
   valid=Math.min(valid,check(a.slice(0,6)));
   if(valid)count++;
   if(valid===2)binary++;
  }
 }
 if(!(count===384&&binary===(src===tgt?(src===1?2:4):0)))throw Error(JSON.stringify({src,tgt,count,binary}));
 return {src,tgt,abelian:count,class2:binary};
}
for(let i of [1,3])for(let j of [1,3])console.log(coefficient(i,j))
