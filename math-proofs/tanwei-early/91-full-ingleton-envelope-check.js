// #91 附件：只验有限代数，不作为任意分布证明的替代。
// 运行 Node.js；不使用第三方包。两例都固定 λ=s=1/2，作为一阶方程的试件，
// 并不声称 λ,s 在此处恰是 Z 的真实偏导。
(() => {
'use strict';
function assert(b,n){if(!b)throw Error('failed: '+n)}
const lists={};
for(let m=3;m<=6;m++){
 let ok=[];
 for(let a=0;a<=m;a++)for(let b=a+1;b<=m;b++)for(let c=b+1;c<=m;c++){
  let R=[a,b,c].map(s=>'0'.repeat(m-s)+'1'.repeat(s));
  if(new Set(Array.from({length:m},(_,j)=>R.map(x=>x[j]).join(''))).size===m)
    ok.push(R.join('/'));
 }
 lists[m]=ok;
}
assert(JSON.stringify(lists)===JSON.stringify({3:['000/001/011','001/011/111'],4:['0001/0011/0111'],5:[],6:[]}), 'stairs');
function example(m){
 const d=m===3?5n:3n;
 const abs=x=>x<0n?-x:x;
 const gcd=(x,y)=>y?gcd(y,x%y):abs(x);
 function K(a,b=0,c=1){a=BigInt(a);b=BigInt(b);c=BigInt(c);assert(c!==0n,'den');let g=gcd(gcd(a,b),c);g=c<0n?-g:g;return [a/g,b/g,c/g]}
 const Z=K(0),O=K(1);
 const plus=([a,b,c],[x,y,z])=>K(a*z+x*c,b*z+y*c,c*z);
 const neg=([a,b,c])=>[-a,-b,c];
 const sub=(x,y)=>plus(x,neg(y));
 const times=([a,b,c],[x,y,z])=>K(a*x+d*b*y,b*x+a*y,c*z);
 const inv=([a,b,c])=>K(a*c,-b*c,a*a-b*b*d);
 const div=(v,w)=>times(v,inv(w)), sq=v=>times(v,v);
 const eq=(v,w)=>sub(v,w).slice(0,2).every(x=>x===0n);
 const pos=([a,b,c])=>a>=0n?(b>=0n?a+b>0n:a*a>d*b*b):(b>0n&&a*a<d*b*b);
 const sum=arr=>arr.reduce(plus,Z);
 const zip=(a,b,fn)=>a.map((x,i)=>fn(x,b[i]));
 const dot=(a,b)=>sum(zip(a,b,times));
 const mul=(A,v)=>A.map(r=>dot(r,v));
 const tr=A=>A[0].map((_,i)=>A.map(r=>r[i]));
 const rem=(a,b,t)=>zip(a,b,(x,y)=>sub(x,times(t,y)));
 function solve(A,b){
  const M=A.map((r,i)=>[...r,b[i]]);
  for(let i=0;i<M.length;i++){
   const k=M.findIndex((r,j)=>j>=i&&!eq(r[i],Z));assert(k>=0,'invertible');
   [M[i],M[k]]=[M[k],M[i]];
   M[i]=M[i].map(q=>div(q,M[i][i]));
   for(let j=0;j<M.length;j++)if(j!==i)M[j]=rem(M[j],M[i],M[j][i]);
  }
  return M.map(r=>r[A.length]);
 }
 const parts=m===3?
 [[[-1,1],[2,0],[3,-1]],[[2,0],[1,1],[5,-1]],[[3,-1],[5,-1],[0,2]]]:
 [[[1,0],[0,1],[1,0],[2,-1]],[[-1,1],[3,-1],[3,-1],[-1,1]],[[2,-1],[1,0],[0,1],[1,0]]];
 // m=3: π11=(√5−1)/20; π33=√5/10.
 const pi=parts.map(r=>r.map(([a,b])=>K(a,b,m===3?20:12)));
 const M=lists[m][0].split('/').map(r=>[...r].map(Number));
 const T=pi.map((r,i)=>r.map((v,j)=>M[i][j]?v:Z));
 const w=pi.map(sum),v=tr(pi).map(sum);
 const p=zip(T.map(sum),w,div),q=zip(tr(T).map(sum),v,div);
 const ka2=m===3?sq(K(-5,5,4)):K(18,-9);
 assert(eq(sum(w),O)&&eq(sum(T.map(sum)),K(1,0,2)),'law');
 assert(pi.flat().every(pos),'full support');
 function term(i,j,a){
  const t=a?p[i]:sub(O,p[i]),u=a?q[j]:sub(O,q[j]);
  return times(ka2,times(t,u));
 }
 pi.forEach((r,i)=>r.forEach((l,j)=>{
  const a=M[i][j],g=term(i,j,a);
  assert(eq(g,sq(div(l,times(w[i],v[j])))),'FOC');
  assert(!pos(sub(term(i,j,1-a),g)),'winner');
 }));
 const P=pi.map(r=>r.slice(0,3)),tR=T[1].slice(0,3),tC=T.map(r=>r[2]);
 const b=solve(P,tC),a=solve(tr(P),tR);
 const R=sub(P[1][2],dot(tR,b)),W=div(b[2],sub(b[2],O));
 assert(eq(sq(W),div(term(1,2,1),term(1,2,0)))&&pos(sub(W,O)),'W');
 assert(eq(neg(R),div(P[1][2],sub(W,O))),'residual R');
 const alpha=times(w[1],times(p[1],sub(O,p[1]))),beta=times(v[2],times(q[2],sub(O,q[2])));
 assert(pos(sub(neg(R),alpha))&&pos(sub(neg(R),beta)),'strict slack');
 // 直接构造四维子空间的基。
 const basis=Array.from({length:4},(_,k)=>{
  const vt=[0,1,2].map(j=>j===k?O:Z),t=k===3?O:Z,h=neg(t);
  const uu=rem(mul(P,vt),a,t),vv=rem(vt,b,h);
  return pi.map((row,i)=>row.map((_,j)=>
    sum([uu[i],j<3?vv[j]:Z,i===1&&M[i][j]?t:Z,j===2&&M[i][j]?h:Z])));
 });
 // λ=s=1/2 时直接用格质量定义计算 2Q，不依赖 (10) 的配方。
 const II=pi.flat().map((z,k)=>({k,z,i:Math.floor(k/m),j:k%m,a:M.flat()[k]}));
 function bil(F,G){
  const X=F.flat(),Y=G.flat();
  const all=sum(II.map(({k,z})=>times(z,times(X[k],Y[k]))));
  const group=(name)=>{
   const bins=new Map;
   for(const u of II){
    const key=name.split('').map(c=>u[c]).join(':');
    if(!bins.has(key))bins.set(key,[]);bins.get(key).push(u);
   }
   return sum([...bins.values()].map(Bi=>{
    const mk=X=>sum(Bi.map(({k,z})=>times(z,X[k])));
    return div(times(mk(X),mk(Y)),sum(Bi.map(({z})=>z)));
   }));
  };
  return sub(plus(all,all),sum(['i','ia','j','ja'].map(group)));
 }
 let A=basis.map(u=>basis.map(v=>neg(bil(u,v))));
 for(let f=0;f<4;f++){
  const pivot=A[f][f];assert(pos(pivot),'−2Q ≻ 0');
  for(let j=f+1;j<4;j++)A[j]=rem(A[j],A[f],div(A[j][f],pivot));
 }
 const fmt=([a,b,c])=>'('+a+'+'+b+'√'+d+')/'+c;
 return {m,W:fmt(W),R:fmt(R),alpha:fmt(alpha),beta:fmt(beta),negativeDimensionAtLeast:4};
}
const result={stairs:lists,checks:[example(3),example(4)]};
if(typeof console!=='undefined')console.log(JSON.stringify(result));
return result;
})()
