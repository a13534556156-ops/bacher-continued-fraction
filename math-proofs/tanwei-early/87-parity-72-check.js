// 探微 #87：72 点 Ingleton 证书。Node ≥16；仅用 BigInt 有理区间作断言。
// 结论按 Riis (1) 的 ABCD 方向；最后一行小数是向外舍入，不参与判定。
(() => {
"use strict";
const newGroups = [
  [93513232n, "0000 1010 0101 2121 1212 3232 2323 3333"],
  [27660345n, "1100 0210 2001 0321 3012 1332 3123 2233"],
  [3815934n, "0120 1230 0011 2331 1002 3322 2103 3213"],
  [4014n, "2020 3030 1111 3131 0202 2222 0303 1313"],
  [2383n, "2100 1200 0110 3210 1001 2301 0021 3321 0012 3312 1032 2332 0123 3223 2133 1233"],
  [836n, "3120 0220 1130 2230 3011 0311 2031 1331 2002 1302 3022 0322 1103 2203 3113 0213"],
  [37n, "2200 3110 1301 3021 0312 2032 0223 1133"],
];
function ck(ok, msg) { if (!ok) throw Error(msg); }
function proof(old){
const groups = old ? [74830195n,22122546n,3047259n].map((w,i)=>[w,newGroups[i][1]]) : newGroups;
const atoms = groups.flatMap(([w,L])=>L.split(" ").map(x=>[x,w]));
const N=old?800000000n:1000000000n;
ck(atoms.length===(old?24:72) && new Set(atoms.map(a=>a[0])).size===(old?24:72),"support");
ck(atoms.every(([x,w])=>w>0n && /^[0-3]{4}$/.test(x)) && atoms.reduce((s,[,w])=>s+w,0n)===N,"weights");
const ch=x=>+(x==="1" || x==="2");
ck(atoms.every(([x])=>[...x].reduce((s,c)=>s^ch(c),0)===0),"parity");
// [lo,hi] encloses B times the true real; every term of the series is floored separately.
const B=10n**34n, T=44n;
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
const order="ABCD";
function H(S,extra="") {
  const m=new Map();
  for(const [x,w] of atoms) {
    const y=[...S].map(c=>x[order.indexOf(c)]).join("") + (extra ? ch(x[order.indexOf(extra)]) : "");
    m.set(y,(m.get(y)||0n)+w);
  }
  return add(...[...m.values()].map(w=>scale(lnRatio(w),w)));
}
const pairs=["AB","AC","AD","BC","BD","CD"];
const rs=pairs.map(S=>sub(H(S,[...order].find(c=>!S.includes(c))),H(S)));
ck(rs[0][0]>0n && rs.slice(1).every(r=>r[0]>rs[0][1]),"unique rate AB");
const R=rs[0], V=sub(add(H("ACD"),H("BCD"),H("AB"),H("C"),H("D")),
                     add(H("AC"),H("AD"),H("BC"),H("BD"),H("CD")));
const D=sub(add(H("ACD"),H("BCD"),H("AB")),scale(add(H("ABCD"),R),2n));
ck(V[0]>0n && D[0]>0n,"signs");
if(old){ck(V[0]*10n**12n > D[1]*97387436922n && V[1]*10n**12n < D[0]*97387436923n,"Riis (4)")}else ck(V[0]*10n**12n > D[1]*97392205859n && V[1]*10n**12n < D[0]*97392205860n,"score");
const interval=(a,b,s=14n)=>{ck(a[0]>0n&&b[0]>0n,"positive interval");
  const u=10n**s,fmt=t=>(t/u)+"."+String(t%u).padStart(Number(s),"0");
  return [fmt(a[0]*u/b[1]),fmt((a[1]*u+b[0]-1n)/b[0])];};
const bit=scale(l2,N), report={atoms:atoms.length, rates_bits:rs.map(a=>interval(a,bit)),minusJ_bits:interval(V,bit),D_bits:interval(D,bit),score:interval(V,D)};
return report;
}
const report={old:proof(true),current:proof(false)};
console.log(JSON.stringify(report));return report;
})();
