"use strict";
// #66: finite check of the cyclic wiring ONLY, not a proof of the entropy bound.
let seed=21291,tests=0,windows=0,maxFiber=0;
function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n}
const idx=n=>Array.from({length:n},(_,i)=>i);
function run(r,b,h,mode){
 const sigma=[];
 for(let j=0;j<b;j++){
   const p=idx(r);
   if(mode===1&&j%2===1)p.reverse();
   if(mode===2)for(let i=r-1;i>0;i--){const k=rnd(i+1);[p[i],p[k]]=[p[k],p[i]]}
   sigma.push(...p);
 }
 const s=sigma.length,L=r*h,n=2*r*s+L;
 const reg=idx(r),ids=[],snap=[],before=[],post=[];
 let size=r;
 function tick(z){
   const i=ids.length%r;
   snap.push(reg.slice());ids.push(reg[i]);if(z!==null)reg[i]=z;
 }
 for(const c of sigma){
   before.push(reg[c]);
   for(let i=0;i<r;i++)tick(i===c?size++:null);
   post.push(reg.slice());
 }
 const U0=size;
 for(let i=0;i<L;i++)tick(size++);
 const rev=new Map();
 for(let i=0;i<r;i++){rev.set(i,i);rev.set(post[s-1][i],reg[i]);}
 for(let j=s-1;j>=0;j--){
   if(post[j].some((a,i)=>rev.get(a)!==reg[i]))throw Error("reverse bridge");
   const old=before[j];
   if(!rev.has(old))rev.set(old,size++);
   for(let i=0;i<r;i++)tick(i===sigma[j]?rev.get(old):null);
 }
 if(reg.some((a,i)=>a!==i)||ids.length!==n||size!==L+2*s)throw Error("closure");
 const cnt=new Uint32Array(size);
 for(let j=0;j<n;j++){
   cnt[ids[j]]++;
   for(let i=0;i<r;i++)if(snap[j][(j+i)%r]!==ids[(j+i)%n])throw Error("window");
 }
 for(let i=0;i<size;i++){
   if(!cnt[i]||cnt[i]>2*r-1)throw Error("fiber");
   if(i>=U0&&i<U0+L-r&&cnt[i]!==1)throw Error("interior");
   maxFiber=Math.max(maxFiber,cnt[i]);
 }
 tests++;windows+=n;
}
for(let r=2;r<=10;r++)for(let b=1;b<=8;b++)for(let h of [2,3,5,10])
 for(let mode=0;mode<=2;mode++)run(r,b,h,mode);
console.log({tests,windows,maxFiber});