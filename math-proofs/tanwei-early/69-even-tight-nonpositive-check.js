// 探微 | §3 and §4 integer controls. JS BigInt, Node 18+, no dependencies.
"use strict";
const ok=(b,s="check failed")=>{if(!b)throw Error(s)};
const seq=k=>Array.from({length:k},(_,i)=>i);
let tested=0,checks=0,facechecks=0;
for(let r=3;r<=15;r++)for(let n=r+1;n<=5*r;n++){
 const rows=seq(n).map(i=>seq(r).map(j=>(i+j)%n));
 const masks=seq(n).map(()=>0n),faces=new Map();
 rows.forEach((edge,a)=>edge.forEach(x=>{
  masks[x]|=1n<<BigInt(a);
  let f=edge.filter(y=>x!==y).sort((a,b)=>a-b).join(",");
  if(!faces.has(f))faces.set(f,[]);faces.get(f).push(a)
 }));
 const lists=[];
 for(let i=0;i<n;i++)for(let j=0;j<i;j++){
  let s=masks[i]&masks[j],count=s.toString(2).split("1").length-1;
  ok(count===Math.max(r-i+j,0)+Math.max(r-n+i-j,0));
  if(count===r-1)lists.push(s);
  checks++
 }
 ok(lists.length===(n===r+1?n*(n-1)/2:n));
 let reached=lists[0];for(let i=0;i<lists.length;i++)for(let b of lists)if(b&reached)reached|=b;
 ok(reached===(1n<<BigInt(n))-1n);
 if(n>=r+2){
  let count=seq(n).map(()=>0);
  for(let a of faces.values()){
   ok(a.length<=2);
   if(a.length===2){let d=a[1]-a[0];ok(d===1||d===n-1);for(let i of a)count[i]++}
   facechecks++
  }
  ok(count.every(c=>c===2))
 }
 tested++
}
console.log({tested,checks,facechecks});
// C_8^(4), z=1/4, c=256. D=3. Sum over all compatible sets by masks of occupied windows.
const n=8,r=4,c=256n,w=4n*c**3n;
let pairs=0,dp=Array(256).fill(0n);dp[0]=1n;
for(let i=0;i<n;i++)for(let j=0;j<i;j++){
 let mask=0,d=0;
 for(let k=0;k<n;k++)if((i+n-k)%n<r&&(j+n-k)%n<r){mask|=1<<k;d++}
 if(!d)continue;
 pairs++;
 let out=dp.map(v=>v*w);
 for(let m=0;m<256;m++)if(!(m&mask))out[m|mask]+=dp[m]*(-c)**BigInt(d);
 dp=out
}
const top=dp.reduce((a,b)=>a+b),bot=(w+1n)**BigInt(pairs);
ok(pairs===24);ok(5n*top< -bot);
console.log({pairs,negativeMargin:"injective expectation below -1/5",
  floorAbsPermillion:(-1000000n*top/bot).toString()});
