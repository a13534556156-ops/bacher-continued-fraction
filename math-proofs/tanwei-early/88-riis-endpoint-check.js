// 探微 #88；Node≥16。整数区间证明 Riis 端点为 F 的相对内点。无需第三方库。
(()=>{
"use strict";
function ck(ok,msg){if(!ok)throw Error(msg);}
const rows=[
  "0000 1010 0101 2121 1212 3232 2323 3333",
  "1100 0210 2001 0321 3012 1332 3123 2233",
  "0120 1230 0011 2331 1002 3322 2103 3213",
  "2020 3030 1111 3131 0202 2222 0303 1313",
].map(x=>x.split(" "));
const all=rows.flat(),ch=x=>+(x==="1"||x==="2");
ck(new Set(all).size===32 && all.length===32 && rows.every(t=>t.length===8),"support");
ck(all.every(x=>/^[0-3]{4}$/.test(x)&&[...x].reduce((s,c)=>s^ch(c),0)===0),"parity");
const N=8000000000n; 
// [lo,hi] encloses B times the true real; every term of the series is floored separately.
const B=10n**72n, T=90n;
ck(3n*B < 3n**(2n*T+1n),"tail");
function twiceAtanh(a,b) {
  ck(0n<=a && 3n*a<=b && b>0n,"argument");
  let p=a,q=b,lo=0n;
  for(let j=0n;j<T;j++) {lo+=2n*B*p/((2n*j+1n)*q);p*=a*a;q*=b*b;}
  return [lo,lo+T+1n];
}
const scale=([a,b],u)=>u>=0n?[u*a,u*b]:[u*b,u*a];
const add=(...xs)=>xs.reduce(([a,b],[c,d])=>[a+c,b+d],[0n,0n]);
const sub=(a,b)=>add(a,scale(b,-1n));
const l2=twiceAtanh(1n,3n), cache=new Map();
function lnRatio(w) {
  if(cache.has(w))return cache.get(w);
  let k=0n,x=w;
  while(2n*x<=N){k++;x*=2n;}
  const out=add(scale(l2,k),twiceAtanh(N-x,N+x));
  cache.set(w,out);return out;
}

const bit=scale(l2,N),order="ABCD";
function point(dp=0n,dq=0n,du=0n) {
 const w=[748301950n+dp-du,221225460n+dq,30472590n-dp-dq,du];
 const atoms=rows.flatMap((u,i)=>u.map(x=>[x,w[i]])).filter(a=>a[1]>0n);
 ck(atoms.reduce((s,[,t])=>s+t,0n)===N,"weight");
 function a(S,extra=""){
    const m=new Map();
    for(const [x,v] of atoms) {
      const y=[...S].map(c=>x[order.indexOf(c)]).join("")+(extra?ch(x[order.indexOf(extra)]):"");
      m.set(y,(m.get(y)||0n)+v);
    }
    return [...m.values()].sort((x,y)=>x<y?-1:x>y?1:0);
 }
 function H(S,extra=""){return add(...a(S,extra).map(w=>scale(lnRatio(w),w)))}
 for(const t of [["A","B","C","D"],["AC","BD"],["AD","BC"]])
    ck(t.every(s=>String(a(s))===String(a(t[0]))),"profile");
 for(const t of ["ABC","ABD","ACD","BCD"])ck(a(t).length===atoms.length,"triple");
 ck(a("AB","C").length===atoms.length,"AB+chiC");
 const pairs=["AB","AC","AD","BC","BD","CD"];
 const rs=pairs.map(S=>sub(H(S,[...order].find(i=>!S.includes(i))),H(S)));
 ck(rs[0][0]>0n&&rs.slice(1).every(z=>z[0]>rs[0][1]),"bottleneck");
 const R=rs[0];
 return ["A","AC","AD","CD","ABCD"].map(S=>sub(H(S),scale(R,BigInt(Math.min(3,S.length)))));
}
const labels=[3,5,9,6,10,7,11,13,14,15];
function R(S) {
 const common=1000;
 const mixed=(S&12)?2:((S&1)+((S>>1)&1));
 return BigInt(common+mixed+labels.filter(t=>t&S).length);
}
ck([1,2,4,8].every(s=>R(s)===1008n) && [5,6,9,10,12].every(s=>R(s)===1011n)
 && [3,7,11,13,14,15].every(s=>R(s)===1012n),"full-dimensional reserve");
const M=[point(2000n),point(0n,2000n),point(-2000n,-2000n),point(0n,0n,1n),[1,5,9,12,15].map(s=>scale(bit,R(s)))];
const goal=point();
function mul([a,b],[c,d]){
 const p=[a*c,a*d,b*c,b*d];
 return [p.reduce((x,y)=>x<y?x:y),p.reduce((x,y)=>x>y?x:y)];
}
// Entries enclose the exact quantities times B*N*ln(2); expand determinant directly.
function det(C){
 if(C.length===0)return [1n,1n];
 return add(...C.map((v,i)=>scale(mul(v[0],det(C.filter((_,j)=>j!==i).map(w=>w.slice(1)))),i%2?-1n:1n)));
}
const den=det(M),sign=den[0]>0n?1n:-1n,dd=scale(den,sign);
ck(dd[0]>0n,"determinant");
const numer=M.map((_,i)=>scale(det(M.map((v,j)=>i===j?goal:v)),sign));
const F=10n**18n;
const coef=numer.map(([a,b])=>{
 ck(a>0n,"Cramer positivity");
 return [a*F/dd[1],(b*F+dd[0]-1n)/dd[0]].map(String);
});
const report={sign:Number(sign),scale:"1e18",coef};
console.log(JSON.stringify(report));return report;
})();
