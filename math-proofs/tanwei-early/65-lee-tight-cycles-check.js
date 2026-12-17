"use strict";
// Finite audit for the explicit fold, independent of the entropy argument.
let pairs=0,windows=0;
for(let r=2;r<=22;r++)for(let ell=2;ell<=76;ell++){
 const d=ell-1,n=r*ell;
 let W=Array.from({length:r},(_,i)=>i),x=[],h=0;
 const used=new Int32Array(d+1),cnt=new Int32Array(d+r);
 for(let j=0;j<n;j++){
   used[h]++;x.push(W[j%r]);cnt[x[j]]++;
   if(j<d){W[j%r]+=r;h++}
   else if(j>=d+r-1&&j<=r*d&&(j-d)%(r-1)===0){W[j%r]-=r;h--}
 }
 if(h!==0||W.some((v,i)=>v!==i)||used.some(v=>v!==r))throw Error("alignment");
 for(let i=0;i<d+r;i++)if(cnt[i]!==Math.min(i,d)-Math.max(0,i-r+1)+1)throw Error("fiber");
 for(let j=0;j<n;j++){
   let lo=n,hi=-1;
   for(let k=0;k<r;k++){
     const a=x[(j+k)%n];lo=Math.min(lo,a);hi=Math.max(hi,a);
     if(a%r!==(j+k)%r)throw Error("color");
   }
   if(lo<0||lo>d||hi-lo!==r-1)throw Error("window");
 }
 windows+=n;pairs++;
}
console.log({pairs,windows});