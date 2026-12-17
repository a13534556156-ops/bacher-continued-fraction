"use strict";
// #64A: K_{1,2,2}. No external data. All weights and comparisons exact.
function certificate(n=25,P=12000n,k=32n,K=256n) {
  const w=new Float64Array(131072),pos=[],val=[];
  let Z=0n,T=0n,top=0,H=0n,weights=[];
  const num=2n*K*P**k;
  for(let i=-n;i<=n;i++) for(let j=-n;j<=n;j++) {
    const q=3*(i*i+i*j+j*j)-i-j;
    if(q<0)throw Error("norm");
    const d=(P+BigInt(q))**k,z=(num+d)/(2n*d);
    if(z===0n)continue;
    pos.push(i*512+j);weights.push(z);
    val.push(Number(z*z));
    w[65536+i*512+j]=Number(z*z);
    Z+=z**3n;
  }
  // In each inner sum, every term and every partial sum is < 2^53.
  if(3n*BigInt(pos.length)*K**4n>=2n**53n)throw Error("width");
  for(let a=0;a<pos.length;a++){
    let row=0;
    for(let b=0;b<pos.length;b++){
      const base=65536-pos[a]-pos[b]; 
      row+=val[b]*(w[base]+w[base+1]+w[base+512]);
    }
    const h=BigInt(row)*BigInt(val[a]);T+=h;
    const x=weights[a],k=BigInt(x.toString(2).length-1);
    H+=h*((k-1n)*256n+x*(256n>>k));
    top=Math.max(top,row);
  }
  // d=T/Z^2.  d^(2+1/m)>5*N^(1/m).
  const m=800n,N=BigInt(pos.length);
  if(!(T**(2n*m+1n)>5n**m*N*Z**(4n*m+2n)))throw Error("gap");
  if(5n*H<=37n*256n*T)throw Error("weight");
  if(2n**222n*T**12500n<=5n**6245n*Z**25010n)throw Error("tight gap");
  console.log({N:String(N),Z:String(Z),T:String(T),H:String(H),top,
    wheelFreeExcess:"1/1250",wheelDensityExcess:"1/625"});
}
certificate();