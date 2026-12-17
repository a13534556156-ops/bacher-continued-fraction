// 探微 | 2FH 弦图转移：node check.js。无依赖。
// 按左右差集枚举，而非按文中 2 个对称代表分类。
"use strict";
{
const seq=n=>Array.from({length:n},(_,i)=>i);
const check=(b,s)=>{if(!b)throw Error(s);};
function junctions(n,D){
 let ans=[],M=Array(n),I=Array(n).fill(-1);
 function rec(i){
  if(i<n){
   for(let d of D){
    let y=(i+d)%n;if(I[y]!==-1)continue;
    I[y]=i;M[i]=y;rec(i+1);I[y]=-1;
   }
   return;
  }
  // 把剩余每个右点缩成连其两个左邻的边，直接转一圈。
  let left=seq(n).map(x=>D.map(d=>(x+d)%n).filter(y=>M[x]!==y));
  let right=seq(n).map(y=>D.map(d=>(y-d+n)%n).filter(x=>I[y]!==x));
  let x=0,old=-1,W=[],seen=new Set();
  do{
    check(!seen.has(x),"multiple visit");seen.add(x);
    let y=left[x].find(z=>z!==old); W.push(x,I[y]);
    old=y;x=right[y].find(z=>z!==x);
  }while(x!==0);
  check(W.length===2*n,"not Hamiltonian");
  let H=seq(n).map(x=>seq(n).map(y=>{
   let p=W.indexOf(x),q=W.lastIndexOf(x);
   return +(W.slice(p+1,q).filter(z=>z===y).length===1);
  }));
  if(n===7){
    let J=H.map((r,i)=>r.map((x,j)=>!x&&i!==j?j:-1).filter(j=>j!==-1));
    check(J.every(r=>r.length===2),"not 2-regular complement");
    let S=new Set([0]);for(let u of S)for(let v of J[u])S.add(v);
    check(S.size===7,"not a C7 complement");
  }else check(H.every(a=>a.reduce((s,v)=>s+v,0)===2),"not triangular");
  ans.push(H);
 }
 rec(0);return ans;
}
const A=junctions(3,[0,1,2]),B=junctions(7,[0,1,3]);check(A.length===6&&B.length===24,"matching count");
function cert(k,b){
 let q=k*b,F=seq(q).map(i=>seq(q).map(j=>i!==j&&Math.floor(i/k)===Math.floor(j/k)?-1:1));
 // 每块顺次取一对辛基，其前各位双置1，当前位为(1,0)或(0,1)。
 let S=q/2,X=seq(q).map(i=>{
   let g=Math.floor(i/k)*(k/2),j=Math.floor(i/2);
   let r=(1<<j)-(1<<g);
   return [r+((i&1)?0:1<<j),r+((i&1)?1<<j:0)];
 });
 const parity=v=>{let p=0;while(v){p^=1;v&=v-1;}return p;};
 // i^p X^a Z^b 在实化空间上是一个带号置换。向量 e_l 用 1+l 编号。
 function apply(i,t){
   let [a,b]=X[i],l=Math.abs(t)-1,z=l>>1;
   let phase=((l&1)+parity(a&b)+2*parity(b&z))%4;
   return Math.sign(t)*(phase>=2?-1:1)*(1+2*(z^a)+(phase&1));
 }
 for(let i=0;i<q;i++)for(let l=1;l<=2<<S;l++){
  check(apply(i,apply(i,l))===l,"not an involution");
  for(let j=0;j<q;j++)check(apply(i,apply(j,l))===F[i][j]*apply(j,apply(i,l)),"wrong sign");
 }
 function Z(H){
   const n=H.length,V=seq(n),prev=V.map(i=>V.filter(j=>j<i&&H[i][j]));
   let z=0,T={},a=Array(n),cnt=Array(b).fill(0);a[0]=0;cnt[0]=1;
   function sum(i,w){
     if(i===n){z+=w;let f=cnt.slice().sort((x,y)=>y-x).join("");T[f]=(T[f]||0)+q*w;return;}
     for(let u=0;u<q;u++){
       let p=w;for(let j of prev[i])p*=F[u][a[j]];
       let h=Math.floor(u/k);cnt[h]++;a[i]=u;sum(i+1,p);cnt[h]--;
     }
   }
   sum(1,1);
   return {value:q*z,types:T};
 }
 let t=Z(A[0]),u=Z(B[0]);
 check(t.value===(q===6?-24:-144)&&u.value===(q===6?11136:-149760),"contraction mismatch");
 console.log({q,dimension:2<<S,matchings:[A.length,B.length],triangle:t,seven:u,Heawood:24*(2<<S)*u.value});
}
cert(6,1);cert(4,3);
}