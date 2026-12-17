/* 探微 | #61 independent exact small-graph checks, run: node 61-chordal-clique-check.js
 * No third-party packages; BigInt for comparisons. Finite checks only.
 */
"use strict";
const assert=(v,msg="assertion failed")=>{if(!v)throw new Error(msg)};
const indices=n=>Array.from({length:n},(_,i)=>i);
function* perms(a){
  if(!a.length)yield [];
  else for(const i of a)for(const t of perms(a.filter(x=>x!==i)))yield [i,...t];
}
function code(G,p){
  let x=0;for(let i=0;i<p.length;i++)for(let j=0;j<i;j++)x=2*x+((G[p[i]]>>p[j])&1);return x;
}
function graph(n,k){
  let g=Array(n).fill(0);
  for(let i=0;i<n;i++)for(let j=0;j<i;j++,k>>=1)if(k&1){g[i]|=1<<j;g[j]|=1<<i}
  return g;
}
function atlas(n){
  let ps=[...perms(indices(n))],seen=new Set(),r=[];
  for(let k=0;k<2**(n*(n-1)/2);k++){
    let g=graph(n,k),id=Math.min(...ps.map(p=>code(g,p)));
    if(!seen.has(id)){seen.add(id);r.push(g)}
  }
  return r;
}
function peo(g){
  let sig="",count=0;
  for(const p of perms(indices(g.length))){
    let ds=[],ok=true;
    for(let i=0;i<p.length && ok;i++){
      let a=p.slice(0,i).filter(t=>(g[t]>>p[i])&1);ds.push(a.length);
      for(let t of a)for(let u of a)if(t!==u&&!((g[t]>>u)&1))ok=false;
    }
    if(ok){let s=ds.sort().join("");if(!count)sig=s;assert(sig===s);count++}
  }return [Array.from(sig,Number),count];
}
function hom(g,t){
  let n=t.length,x=[];
  function rec(i){
    if(i===g.length)return 1;
    let cand=(1<<n)-1;
    for(let j=0;j<i;j++)if((g[i]>>j)&1)cand&=t[x[j]];
    let q=0;
    for(let a=0;a<n;a++)if((cand>>a)&1){x[i]=a;q+=rec(i+1)}
    return q;
  }return BigInt(rec(0));
}
const pow=(x,t)=>BigInt(x)**BigInt(t);
let patterns=[],hosts=[];
for(let m=1;m<=5;m++)hosts.push(...atlas(m));
assert(hosts.length===52);
let orders=0;
for(let g of hosts){
  if(g.every(x=>!x))continue;
  let [ds,c]=peo(g);if(!c)continue;
  patterns.push([g,ds]);orders+=c;
}
let nz=0,z=0,eq=0;
for(let [g,ds] of patterns){
  let iso=g.filter(x=>!x).length,n=g.length-iso;
  for(let s=2;s<=5;s++){
    if(Math.max(...ds)>=s)continue;
    let K=graph(s,2**(s*(s-1)/2)-1);
    let a=0,b=1,c=g.length,d=1;
    for(let j=0;j<=s;j++){
      let h=ds.filter(u=>u>=j).length;
      if(j>0 && (g.length-h)*d<c*j){c=g.length-h;d=j}
      if(j===0)h-=iso;
      if(j<s && h*b>a*(s-j)){a=h;b=s-j}
    }
    for(let t of hosts){
      let e=hom(g,t),r=hom(K,t),N=BigInt(t.length);
      if(!r){z++;continue}
      let lhs=pow(e,b)*pow(N,s*a),rhs=pow(r,a)*pow(N,g.length*b);
      assert(lhs>=rhs,"density");
      assert(pow(e,d)>=pow(r,c),"count");
      if(lhs===rhs){eq++;assert(a*s===n*b || a*(s-1)===ds.filter(x=>x>=1).length*b)}
      nz++;
    }
  }
}
console.log({patterns:patterns.length,hosts:hosts.length,orders,nz,z,eq});
// Recover the integer Gram construction for two small choices, then check
// common-neighbor rigidity even for partial cliques that do not extend to a K_s.
function Gram(j,s,B,m){
  let dot=(a,b)=>a.reduce((p,x,i)=>p+x*b[i],0);
  let groups=new Map(),I=indices(j);
  for(let k=0;k<B**(j*(m-j));k++){
    let Y=I.map(i=>indices(m).map(r=>r<j?+(r===i):1+Math.floor(k/B**((r-j)*j+i))%B));
    let Q=Y.map(x=>Y.map(y=>dot(x,y))),key=JSON.stringify(Q);
    if(!groups.has(key))groups.set(key,[]);groups.get(key).push(Y);
  }
  let [key,S]=[...groups.entries()].sort((a,b)=>b[1].length-a[1].length)[0],Q=JSON.parse(key);
  let U=indices(s).map(i=>I.map(t=>(i+1)**t)),V=U.map(u=>[...new Set(S.map(Y=>JSON.stringify(indices(m).map(k=>dot(u,Y.map(y=>y[k]))))))].map(x=>JSON.parse(x)));
  let L=U.map(u=>U.map(w=>dot(u,Q.map(t=>dot(t,w)))));
  let ok=(i,x,k,y)=>dot(x,y)===L[i][k],q=0,full=0;
  function rec(p){
    if(p.length===s){full++;return}
    let head=p.length;
    for(let x of V[head])if(p.every((y,i)=>ok(i,y,head,x)))rec(p.concat([x]));
  }
  function subsets(ps,xs,b){
    if(ps.length===j){
      for(let k=0;k<s;k++)if(!ps.includes(k)){
        assert(V[k].filter(y=>ps.every((i,t)=>ok(i,xs[t],k,y))).length<=1);
        q++;
      }
      return;
    }
    for(let k=b;k<s;k++)for(let y of V[k])if(ps.every((i,t)=>ok(i,xs[t],k,y)))subsets(ps.concat(k),xs.concat([y]),k+1);
  }
  rec([]);subsets([],[],0);assert(full>=S.length);
  console.log({j,s,B,m,Y:S.length,parts:V.map(v=>v.length),cliques:full,extensionTests:q});
}
Gram(2,4,4,5);Gram(3,5,3,6);
for(let s=3;s<=100;s++)for(let j=0;j<s;j++)for(let k=0;k<s;k++)if(j!==k){
  let h=l=>j===0?Math.max(2-l,0):l<=j?s+1-l:0;
  assert((h(j)*(s-k)-h(k)*(s-j))*s*(s-1)>=(s-j)*(s-k));
}
console.log("all checks passed");
