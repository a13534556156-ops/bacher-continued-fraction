// 探微 | node check.js：独立逐边检查单通道在根不积分时的存活条件。
"use strict";
{
const seq=n=>Array.from({length:n},(_,i)=>i),assert=(a,s)=>{if(!a)throw Error(s);};
function edges(n,type) {
 let e=[];
 for(let i=0;i<n;i++)for(let j=0;j<i;j++){
  let d=Math.min(i-j,n-i+j);
  if(type==="K"||type==="C"&&d===1||type==="J"&&d<=2)e.push([i,j]);
 }
 return {n,type,e};
}
function check(U,B,D){
 const graph=({n,e})=>{
  let g=seq(n).map(()=>seq(n).map(()=>false));for(let [i,j]of e)g[i][j]=g[j][i]=true;return g;
 };
 const g=graph(U),d=graph(D),tab=seq(U.n).map(()=>seq(U.n).map(()=>0));
 for(let i=0;i<D.n;i++){
  let nb=seq(D.n).filter(j=>d[i][j]);let t=0;
  for(let k=0;k<nb.length;k++){
   let h=k===nb.length-1?t:1<<k;tab[i][nb[k]]=h;t^=h;
  }
 }
 const a=[],prev=seq(B.n).map(i=>B.e.filter(([x])=>x===i).map(z=>z[1]));
 let hom=0,partial=0,survive=0;
 function project(i){
  if(i<B.n){
   for(let v of seq(U.n))if(prev[i].every(j=>g[v][a[j]])){a[i]=v;project(i+1);}
   return;
  }
  hom++;
  let L=B.e.filter(([x,y])=>tab[a[x]][a[y]]);
  const par=seq(B.n).map(()=>0);
  // 一个通道可选任意非空边子集；Gray 码枚举。不以真命题作剪枝。
  for(let z=1;z<(1<<L.length);z++){
   let k=31-Math.clz32(z&-z),[x,y]=L[k];
   par[x]^=tab[a[x]][a[y]];par[y]^=tab[a[y]][a[x]];
   partial++;
   let bad=0;for(let j=0;j<B.n;j++)if(par[j])bad++;
   if(bad>1)continue;
   assert(!bad,"a single exceptional root survived");
   survive++;
   let m=z^(z>>1),count=0;while(m){count++;m&=m-1;}
   if(B.type==="C"){
     assert(count===B.n&&D.type==="C"&&D.n<=B.n,"odd cycle failure");
     if(D.n===B.n)assert(new Set(a).size===B.n,"minimal walk not injective");
   }else assert(count===D.e.length&&new Set(a).size===B.n,"invalid complete channel");
  }
 }
 project(0);
 console.log({U:U.type+U.n,B:B.type+B.n,D:D.type+D.n,hom,partial,survive});
}
const K=n=>edges(n,"K"),C=n=>edges(n,"C"),J=edges(7,"J");
for(let [U,B,D] of [[K(5),C(5),C(3)],[K(5),C(5),C(5)],[K(5),C(5),K(4)],
 [K(5),K(5),C(3)],[K(5),K(5),C(5)],[K(5),K(5),K(4)],
 [J,J,C(3)],[J,J,J],[J,C(5),J]])check(U,B,D);
// 带根 C7 的两个挂枝：平均每个根色下的势乘积。
for(let root of [-1,1]){
 let p=0,q=0;
 for(let m=0;m<64;m++){
   let x=[root,...seq(6).map(i=>(m>>i)&1?1:-1)];
   let f=x.reduce((s,u,i)=>s+u*(x[(i+1)%7]-x[(i+2)%7]),0);
   p+=f*x[1]*x[2];q+=f*x[1]*x[3];
 }
 assert(p===64&&q===-64,"root test");console.log({root,p:p/64,q:q/64});
}
}