// 探微 · 70. Standalone ECMAScript, no dependency. Enumerate grids,
// fixing and sorting column 1 by Hamming automorphisms (unsigned support only).
"use strict";
const ok = (a, msg) => { if (!a) throw Error(msg); };
function perms(A) {
  if (!A.length) return [[]];
  return A.flatMap((a,i)=>perms(A.filter((_,k)=>k!==i)).map(p=>[a,...p]));
}
function trial(r,d){
  const f=perms([...Array(r).keys()]), fact=f.length;
  let latin=0, cover=Array(r).fill(0);
  function rowAdd(k) {
    if(k===r) {latin++;return;}
    for(const p of f) {
      if(p.some((x,j)=>cover[j]>>x&1))continue;
      p.forEach((x,j)=>cover[j]^=1<<x); rowAdd(k+1);
      p.forEach((x,j)=>cover[j]^=1<<x);
    }
  }
  rowAdd(0);
  const pow=Array.from({length:d},(_,i)=>r**i), N=r**d;
  const val=(x,i)=>Math.floor(x/pow[i])%r;
  const base=(x,i)=>x-val(x,i)*pow[i];
  const sign=(x,i)=>pow.reduce((s,_,j)=>j>i&&val(x,j)===0?-s:s,1);
  const line=(x,i)=>Array.from({length:r},(_,k)=>base(x,i)+k*pow[i]);
  // Unsorted coordinate lines use their smallest point as identifier, with axis.
  let planeSign=0, planeCount=0;
  for(let x=0;x<N;x++)for(let i=0;i<d;i++)for(let j=i+1;j<d;j++){
    if(val(x,i)||val(x,j))continue;
    let s=1; for(let k=0;k<r;k++)s*=sign(x+k*pow[i],j)*sign(x+k*pow[j],i);
    if(r%2===0)ok(s===-1,"plane sign");planeSign+=s;planeCount++;
  }
  const rows=Array.from({length:r},(_,a)=>pow.flatMap((_,i)=>{
    const L=line(a,i), pos=val(a,i);
    return f.filter(p=>p[0]===pos).map(p=>[i,...p.map(t=>L[t])]);
  }));
  let R=[], single=0, other=0, scans=0;
  // Every second-column point comes from the row candidates above.
  const points=[...new Set(rows.flat().flatMap(z=>z.slice(1)))];
  const axy=new Map();
  for(const x of points)for(let i=0;i<d;i++)for(const y of line(x,i))
    if(x!==y)axy.set(x*N+y,i);
  function axis(j){
    let x=R[0][j],y=R[1][j],i=axy.get(x*N+y);
    if(i===undefined)return -1;
    let mask=(1<<val(x,i))|(1<<val(y,i));
    for(let k=2;k<r;k++){
      const z=R[k][j];
      if(axy.get(x*N+z)!==i)return -1;
      mask|=1<<val(z,i);
    }
    return mask===(1<<r)-1?i:-1;
  }
  function go(k){
    if(k<r) { for(const z of rows[k]){R[k]=z;go(k+1);}return; }
    scans++;
    const C=[0];
    for(let j=2;j<=r;j++){
      let u=axis(j); if(u<0)return; C.push(u);
    }
    let i=R[0][0];
    ok(C.every(v=>v===0)&&R.every(a=>a[0]===i),"unexpected directions");
    if(i===0)single++;
    else{
      for(let a=0;a<r;a++)for(let j=1;j<=r;j++)
        ok(R[a][j]===R[0][j]+a,"not full plane");
      other++;
    }
  }
  go(0);
  const allColumns=d*r**(d-1)*fact;
  ok(single*allColumns===d*r**(d-1)*latin,"Latin count");
  ok(other*allColumns===2*planeCount*fact**2,"plane count");
  const total=single*allColumns+2*planeSign*fact**2;
  if(r===4) ok(latin===576&&total===d*r**(d-2)*(5-d)*576,"check r=4");
  return {r,d,scans,latin,single,other,planeCount,total};
}
for(const r of [3,4])for(let d=2;d<=6;d++)console.log(trial(r,d));