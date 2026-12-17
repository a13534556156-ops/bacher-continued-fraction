/* 探微 | #63: enumerate independent bit columns and verify the rational exponent.
 * Usage: node 63-hamming-octahedron-check.js   No dependencies; no random trials.
 */
"use strict";
const ok=(b)=>{if(!b)throw Error("verification failed")};
const hist=Array(13).fill(0);
for(let bits=0;bits<64;bits++){
  let k=0;
  for(let i=0;i<6;i++)for(let j=0;j<i;j++)
    if((i>>1)!==(j>>1) && ((bits>>i)&1)===((bits>>j)&1)) k++;
  hist[k]++;
}
ok(hist.join(",")==="0,0,0,0,18,0,32,0,12,0,0,0,2");
const a=11n,b=32n;
let nZ=0n,dZ=64n*b**12n;
for(let j=0;j<=12;j++) nZ+=BigInt(hist[j])*a**BigInt(j)*b**BigInt(12-j);
const nX=a**280n*dZ**64n,dX=b**280n*nZ**64n;
const nY=3n**3n*61n**61n,dY=16n**3n*48n**61n;
ok(nX>dX&&nY>dY);
ok(nX**625n*dY**2791n>dX**625n*nY**2791n);
// Direct floating values below report only; they are not used in the proof.
const I=(3*Math.log(3/16)+61*Math.log(61/48))/64;
const J=35/8*Math.log(11/32)-Math.log(Number(nZ)/Number(dZ));
console.log({hist,I,J,estimate:J/I,verified:"J/I > 2791/625 by exact integers"});
