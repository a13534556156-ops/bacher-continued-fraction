// 探微 | K_{3,3} 的 40×40 整数 Gram 证书；node check.js
// 无依赖；不用浮点近似，也不需要先接受手工分类。
"use strict";
{
const n=11, ord=(i,j,k)=>(i*n+j)*n+k;
const basis=i=>Array.from({length:n},(_,j)=>BigInt(i===j));
const vec=parts=>basis(-1).map((_,j)=>parts.reduce((s,[i,c])=>s+(i===j?BigInt(c):0n),0n));
function certificate(A){
 const T=Array(n**3).fill(0n),X=[];
 function sym(i,j,k,c){
   for(const [a,b,d] of [[i,j,k],[i,k,j],[j,i,k],[j,k,i],[k,i,j],[k,j,i]])
     T[ord(a,b,d)]=BigInt(c);
 }
 for(const [i,j,k,c] of [[0,4,8,A],[1,5,6,A],[2,3,7,A],[0,5,7,-A],[1,3,8,-A],[2,4,6,-A],[1,9,10,1],[3,9,10,1]]){
   sym(i,j,k,c);
   for(const s of [-1,1])for(const u of [-1,1])X.push(vec([[i,c*s*u],[j,u],[k,s]]));
 }
 for(const [i,j] of [[0,9],[4,10]]){
   sym(i,j,j,2);
   X.push(vec([[i,1],[j,2]]),vec([[i,1],[j,-2]]),vec([[i,-1]]),vec([[i,-1]]));
 }
 const triples=[];
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let k=0;k<n;k++){
   const c=T[ord(i,j,k)],p=X.reduce((s,x)=>s+x[i]*x[j]*x[k],0n);
   if(p!==4n*c)throw Error("third moment mismatch");
   if(c)triples.push([i,j,k,c]);
 }
 let sum=0n;
 for(const a of triples)for(const b of triples)for(const c of triples)
   sum+=a[3]*b[3]*c[3]*T[ord(a[0],b[0],c[0])]*T[ord(a[1],b[1],c[1])]*T[ord(a[2],b[2],c[2])];
 if(sum!==1440n-216n*BigInt(A)**2n)throw Error("Z mismatch");
 return {X,sum};
}
for(let A=-4;A<=4;A++)certificate(A);
const {X,sum}=certificate(3);
const G=X.map(row=>X.map(col=>row.reduce((s,x,i)=>s+x*col[i],0n)));
let z=0n;
for(const a of G)for(const b of G)for(const c of G){
 let w=0n; for(let i=0;i<G.length;i++)w+=a[i]*b[i]*c[i]; z+=w**3n;
}
if(z!==4n**6n*sum||z!==-2064384n||X.length!==40)throw Error("Gram mismatch");
const table={};
for(let m=0;m<512;m++){
 let h=[0,0,0,0];
 for(let i=0;i<3;i++){
  let a=0,b=0;for(let j=0;j<3;j++){a+=(m>>(3*i+j))&1;b+=(m>>(3*j+i))&1;}
  h[a]++;h[b]++;
 }
 if(!h[1]){let key=[h[0],h[2],h[3]].join("");table[key]=(table[key]||0)+1;}
}
const expected={"600":1,"240":9,"132":6,"060":6,"042":18,"024":9,"006":1};
if(Object.keys(table).length!==7||Object.entries(expected).some(([k,v])=>table[k]!==v))throw Error("binary counts");
console.log({rows:X.length,columns:n,Z:String(sum),hom:String(z),binary:table});
}