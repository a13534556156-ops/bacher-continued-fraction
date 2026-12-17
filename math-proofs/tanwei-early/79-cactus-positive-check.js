"use strict";
// 探微 #79. Node >=16, no external packages.
function assert(x,msg="assertion"){if(!x)throw Error(msg)}
function path_check(k){
 // Physical closed walks with a single marked 0--1 edge incident at time 0.
 const paths=[];
 function rec(p){
  if(p.length<=k){
   let a=p[p.length-1];for(let step of [1,k-1])rec([...p,(a+step)%k]);return
  }
  if(p[k])return;
  const edges=p.slice(0,k).map((v,i)=>(v+1)%k===p[i+1]?v:p[i+1]);
  if(edges.filter(e=>!e).length!==1||edges[0]!==0&&edges[k-1]!==0)return;
  paths.push({p:p.slice(0,k),c:1})
 }
 rec([0]);let tests=0;
 for(let w=0;w<(1<<k);w++){
  let counts=Array(1<<k).fill(0);
  for(let {p,c} of paths)counts[p.reduce((v,i,j)=>v+((w>>i&1)<<j),0)]+=c;
  let rev=w&1;for(let j=1;j<k;j++)rev+=(w>>(k-j)&1)<<j;
  for(let a=0;a<counts.length;a++){assert(counts[a]===((w===a)+(rev===a)));tests++}
 }
 return {k,physical:paths.length,alive:paths.filter(x=>x.c).length,tests};
}
console.log([4,6,8].map(path_check));
// Bell diagonal check in unnormalized integers. O columns vec(P), O' O = d I.
function bell(d){
 let P=[];for(let u=0;u<d;u++)for(let v=0;v<d;v++){
  let h=Array(d*d).fill(0);
  for(let i=0;i<d;i++)h[(i^u)*d+i]=(-1)**((v&i).toString(2).split('1').length-1);
  P.push(h)
 }
 for(let i=0;i<d*d;i++)for(let j=0;j<d*d;j++)
  assert(P[i].reduce((s,x,t)=>s+x*P[j][t],0)===(i===j?d:0));
 for(let p of P)for(let i=0;i<d;i++)for(let j=0;j<d;j++){
  let a=0;for(let v=0;v<d;v++)a+=p[i*d+v]*p[j*d+v];
  assert(a===(i===j?1:0))
 }
 return d;
}
console.log([1,2,4,8].map(bell));
// Enumerate decoration words. Same terminal colour iff positions in same stabilizer orbit.
// 0 no leaves, 1 one leaf, 2 two leaves, 3 three leaves. Odd means bad.
const I=[1,0,0,1],J=[1,0,0,-1],neg=[-1,0,0,-1];
function rot(a){return [Math.cos(a),-Math.sin(a),Math.sin(a),Math.cos(a)]}
function T([a,b,c,d]){return [a,c,b,d]}
function mul([a,b,c,d],[x,y,z,t]){return[a*x+b*z,a*y+b*t,c*x+d*z,c*y+d*t]}
function word(w){
 let n=w.length,p=n,r=[];
 for(let i=0;i<n;i++){
  if(i&&p===n&&w.every((v,j)=>v===w[(j+i)%n]))p=i;
  if(w.every((v,j)=>v===w[(i+n-j)%n]))r.push(i);
 }
 let k=n/p,colour=w.map((v,i)=>r.length?Math.min(i%p,(r[0]+n-i)%p):i%p);
 const eligible=r.some(i=>i%2===0&&!(w[i/2]&1)&&!(w[(i+n)/2]&1));
 let D={},E={},kind;
 function mark(a,d){assert(w[a]&1);D[colour[a]]=d}
 function edge(a,b,x){a=colour[a];b=colour[b];assert(!E[[a,b]]);
   if(a===b)assert(x[1]===x[2]);E[[a,b]]=x;E[[b,a]]=T(x);
 }
 if(!r.length){kind="free";edge(0,1,rot(Math.PI/k))}
 else if(p%2===0&&r[0]%2){kind="edges";let a=(r[0]+1)/2;
  edge((a+n-1)%n,a,J);edge(a+p/2-1,(a+p/2)%n,mul(J,rot(Math.PI/k)));
 }else{
  let a=r.find(i=>i%2===0)/2;
  if(p%2){
    if(!(w[a]&1)){assert(eligible);return "good"}
    kind="oddP";mark(a,J);let b=a+(p-1)/2;edge(b,(b+1)%n,mul(J,rot(Math.PI/k)))
  }else{
    let b=(a+p/2)%n;
    if(k%2){
     if(!(w[a]&1)&&!(w[b]&1)){assert(eligible);return "good"}
     kind="oddK";mark(w[a]&1?a:b,neg)
    }else{
     if(!(w[a]&1)||!(w[b]&1)){assert(eligible);return "good"}
     kind="evenK";mark(a,J);mark(b,J);edge(a,a+1,rot(Math.PI/(2*k)));
    }
  }
 }
 assert(!eligible);
 let Q=I;for(let i=0;i<n;i++){let a=colour[i],b=colour[(i+1)%n];Q=mul(mul(Q,D[a]||I),E[[a,b]]||I)}
 assert(Math.abs(Q[0]+Q[3]+2)<1e-8);
 return kind;
}
for(let [n,m] of [[4,4],[6,4],[8,4],[10,3]]){
 let cases={};for(let i=0;i<m**n;i++){
   let w=Array.from({length:n},(_,j)=>Math.floor(i/m**j)%m),s=word(w);
   cases[s]=(cases[s]||0)+1
 }
 console.log({n,m,cases})
}

// Compare structural recursion against all involutions on connected cacti up to six vertices.
function involutions(n){
 const lists=[];
 function go(p){
   let i=p.indexOf(-1);if(i<0){lists.push(p);return}
   for(let j=i;j<n;j++)if(p[j]===-1){let q=p.slice();q[i]=j;q[j]=i;go(q)}
 }
 go(Array(n).fill(-1));return lists
}
function stable(A,list){
 let n=A.length;
 test:for(let p of list){
  let fixed=0;
  for(let i=0;i<n;i++){
   if(p[i]===i)fixed|=1<<i;
   for(let j=i+1;j<n;j++)if(((A[i]>>j)&1)!==((A[p[i]]>>p[j])&1))continue test
  }
  for(let i=0;i<n;i++)if((fixed>>i&1)&&A[i]&fixed)continue test;
  let free=(1<<n)-1-fixed;
  while(free){
   let i=31-Math.clz32(free),c=reach(A,i,free);
   if(c>>p[i]&1)continue test;
   free^=c
  }
  return true;
 }
 return false
}
function reach(A,i,mask){
 let b=1<<i;
 for(;;){let c=b;for(let j=0;j<A.length;j++)if((b>>j)&1)c|=A[j]&mask;if(c===b)return c;b=c}
}
function cactus(A){
 // Enumerate simple cycles at the unique smallest vertex and break reversal ties.
 let n=A.length,B=[],used=Array(n).fill(0),ok=true;
 for(let i=0;i<n;i++){
  function travel(path){
   const v=path[path.length-1];
   if(path.length>=3&&A[v]>>i&1&&path[1]<v){
    for(let j=0;j<path.length;j++){
     let x=path[j],y=path[(j+1)%path.length];
     if(used[x]>>y&1){ok=false;return}
     used[x]|=1<<y;used[y]|=1<<x;
    }
    B.push(path)
   }
   for(let j=i+1;j<n&&ok;j++)if((A[v]>>j&1)&&!path.includes(j))travel([...path,j])
  }
  travel([i]);if(!ok)return null;
 }
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if((A[i]>>j&1)&&!(used[i]>>j&1))B.push([i,j]);
 return B
}
function criterion(n,B){
 if(n===1)return true;
 let T=Array.from({length:n+B.length},()=>[]);
 B.forEach((b,i)=>b.forEach(x=>{T[x].push(n+i);T[n+i].push(x)}));
 let S=T.map((_,i)=>i);
 while(S.length>1){S=S.filter(u=>T[u].filter(v=>S.includes(v)).length>=2);assert(S.length)}
 function root(v,from){
   let sub=T[v].filter(b=>b!==from).map(b=>branch(b,v)),counts=new Map();
   for(let b of sub)counts.set(b.id,1+(counts.get(b.id)||0));
   return {id:"("+sub.map(b=>b.id).sort().join("|")+")",good:sub.every(b=>b.can||!(counts.get(b.id)%2))}
 }
 function branch(b,v){
   let seq=B[b-n],i=seq.indexOf(v),arr=seq.slice(i+1).concat(seq.slice(0,i)).map(u=>root(u,b));
   let x=arr.map(t=>t.id).join(","),y=arr.map(t=>t.id).reverse().join(",");
   return{id:"["+(x<y?x:y)+"]",can:seq.length>=4&&seq.length%2===0&&x===y&&arr[seq.length/2-1].good}
 }
 const z=S[0];if(z<n)return root(z,-1).good;
 let vertices=B[z-n];if(vertices.length<4||vertices.length%2)return false;
 return vertices.some(v=>root(v,z).good&&branch(z,v).can)
}
for(let n=1;n<=6;n++){
 let checks=0,ok=0,list=involutions(n);
 for(let m=0;m<(1<<(n*(n-1)/2));m++){
  let A=Array(n).fill(0),k=0;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(m>>(k++)&1){A[i]|=1<<j;A[j]|=1<<i}
  if(reach(A,0,(1<<n)-1)!==(1<<n)-1)continue;
  let B=cactus(A);if(!B)continue;
  let s=stable(A,list);assert(s===criterion(n,B),JSON.stringify({n,A,B,s}));
  ok+=+s;checks++
 }
 console.log({n,checks,ok})
}
