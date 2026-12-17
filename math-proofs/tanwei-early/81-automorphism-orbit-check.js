"use strict";
// #81. Exact formal ratio of response polynomials in y=1/q; groups work over F_3.
function assert(x,m){if(!x)throw Error(JSON.stringify(m))}
function permutations(xs){return xs.length?xs.flatMap(x=>permutations(xs.filter(y=>x!==y)).map(ys=>[x,...ys])):[[]]}
function block(col,extra=false){
 const n=col.length,E=n===2?[[0,1]]:Array.from({length:n},(_,i)=>[i,(i+1)%n]);
 if(extra)E.push([0,2]);
 let V=Array.from({length:n},(_,i)=>i),edge=(a,b)=>E.some(([i,j])=>(i===a&&b===j)||(i===b&&j===a));
 let aut=permutations(V).filter(p=>V.every(i=>col[i]===col[p[i]])&&E.every(([i,j])=>edge(p[i],p[j])));
 return{col,E,n,V,aut}
}
const catalogue=[block("00"),block("01"),block("000"),block("001"),block("0000"),block("0011"),block("0101"),block("0000",true)];
function profiles(arc){
 return catalogue.flatMap(B=>{
  const marks=arc?B.E.flatMap(([i,j])=>[[i,j],[j,i]]):B.V.map(i=>[i]);
  return marks.filter(m=>B.aut.every(p=>m.map(i=>p[i]).join("")>=m.join(""))).map(m=>{
   let [x,y]=m;if(!arc)y=B.E.find(e=>e.includes(x)).find(t=>t!==x);
   return{B,m,x,y,stab:B.aut.filter(p=>m.every(i=>i===p[i])).length}
  })
 })
}
function probe(C,B){
 const m=B.B.E.length,N=1<<m,n=B.B.n,L=n+n*(n-1)/2;
 function prime(a){return (a%3+3)%3}
 function mul(x,y){
  let z=Array(L),l=n;for(let i=0;i<n;i++)z[i]=prime(x[i]+y[i]);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,l++)z[l]=prime(x[l]+y[l]+x[i]*y[j]-x[j]*y[i]);
  return z
 }
 const zero=Array(L).fill(0);
 function step(i,j){let x=zero.slice(),y=zero.slice();x[i]=2;y[j]=1;return mul(x,y)}
 const edges=B.B.E.map(([i,j])=>i===B.y&&j===B.x?[j,i]:[i,j]);
 let opts=edges.map(([i,j])=>C.B.E.flatMap(([a,b],e)=>[[a,b],[b,a]].filter(([s,t])=>B.B.col[i]===C.B.col[s]&&B.B.col[j]===C.B.col[t]).map(([s,t])=>({
   s,t,e,ij:step(i,j),ji:step(j,i),star:i===B.x&&j===B.y&&s===C.x&&(C.m.length===1||t===C.y)
 }))));
 function table(){return Array.from({length:N},()=>Array(m+1).fill(0))}
 let pos=table(),der=table(),ratio=table(),att=C.B.V.map(()=>[]);
 function place(i,mask,used,mark){
  if(i===m){
   let val=[],rank=0;
   for(let v of C.B.V)if(!val[v]){
    val[v]=zero;let q=[v];
    for(let u of q)for(let [w,g] of att[u]){
     let y=mul(val[u],g);if(val[w]){if(val[w].some((a,i)=>a!==y[i]))return}
     else{val[w]=y;rank++;q.push(w)}
    }
   }
   pos[mask][rank]++;if(mark)der[mask][rank]++;return
  }
  place(i+1,mask,used,mark);
  for(let {s,t,e,ij,ji,star} of opts[i])if(!(used>>e&1)){
   att[s].push([t,ij]);att[t].push([s,ji]);
   place(i+1,mask|1<<i,used|1<<e,mark||star);
   att[s].pop();att[t].pop()
  }
 }
 place(0,0,0,false);
 for(let mask=1;mask<N;mask++){
   let out=der[mask].slice();
   for(let a=(mask-1)&mask;a;a=(a-1)&mask){
     let b=mask^a;
     for(let i=1;i<m;i++)if(ratio[a][i])for(let j=1;i+j<=m;j++)out[i+j]-=ratio[a][i]*pos[b][j];
   }
   ratio[mask]=out
 }
 return ratio[N-1]
}
for(let arc of [false,true]){
 let ps=profiles(arc),pairs=0,noise=0,lower=0;
 for(let c of ps)for(let b of ps){
  let ans=probe(c,b),r=b.B.n-1;
  assert(ans.slice(0,r).every(v=>v===0),[c,b,ans]);
  if(c.B.E.length<=b.B.E.length)assert(ans[r]===(c===b?c.stab:0),[c,b,ans]);
  if(c.B.E.length>b.B.E.length&&ans[r])lower++;
  if(ans.slice(r+1).some(v=>v!==0))noise++;
  pairs++;
 }
 console.log({arc,profiles:ps.length,pairs,noise,lower})
}
