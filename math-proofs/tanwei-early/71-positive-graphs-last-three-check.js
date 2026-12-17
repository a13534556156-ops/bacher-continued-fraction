// 探微 · 71  Three candidate kernels in Positive graphs, arXiv:1205.6510v2 p16.
// Standalone ECMAScript; all target counts use exact safe integers.
"use strict";
const check=(x,s)=>{if(!x)throw Error(s);};
const range=n=>Array.from({length:n},(_,i)=>i);
const digits=(x,b,n)=>range(n).map(()=>{const r=x%b;x=Math.floor(x/b);return r;});
const par=x=>{let t=1;while(x){x&=x-1;t=-t;}return t;};
const adj=(i,j,n)=>(i-j+n)%n===1||(j-i+n)%n===1;
// G2. Direct projection enumeration for C5[2]; then sum signs on the 4^5 block sums.
{
 const all=[];let cnt=0;
 function rec(){
   let k=all.length;
   if(k===10){cnt++;check(range(5).every(i=>all[2*i]===all[2*i+1]),"G2 twins");return;}
   for(let x=0;x<5;x++){
     if(k>=2&&![0,1].every(b=>adj(x,all[2*((k>>1)-1)+b],5)))continue;
     if(k>=8&&![0,1].every(b=>adj(x,all[b],5)))continue;
     all.push(x);rec();all.pop();
   }
 }
 rec();
 let s=0;
 for(let k=0;k<4**5;k++){
    let a=digits(k,4,5),w=par(a[4]&a[0])*(-1)**((a[4]&1)*(a[0]>>1));
    for(let i=0;i<4;i++)w*=par(a[i]&a[i+1]);s+=w;
 }
 check(cnt===10&&s===-32,"G2");
 console.log({G2projection:cnt,G2signedSumOnBlocks:s,G2raw:cnt*s*4**5});
}
// G3. Integrate each independent B in the 38-point host by summing all 32 signs.
{
 const X=range(6), B=range(64).filter(m=>par(m)===1);
 const S=range(64).map(m=>B.reduce((a,z)=>a+par(z&m),0));
 const edge=(i,j)=>!adj(i,j,6)?0:i+j===5&&Math.abs(i-j)===5?-1:1;
 let pure=0,mixed=0;
 for(let k=0;k<6**6;k++){
    const a=digits(k,6,6);let w=1,b=0;
    for(let i=0;i<6;i++){w*=edge(a[i],a[(i+1)%6]);b^=1<<a[i];}
    pure+=w*S[b]**4;
 }
 for(let k=0;k<6**7;k++){
    const a=digits(k,6,7);let w=1,b=0;
    for(let j=3;j<7;j++){b^=1<<a[j];for(let i=0;i<3;i++)w*=edge(a[i],a[j]);}
    if(!w)continue;
    for(let i=0;i<3;i++)w*=S[b^(1<<a[i])^(1<<a[(i+1)%3])];
    mixed+=2*w;
 }
 check(pure===-12*32**4&&mixed===96*32**3&&pure+mixed===-9437184,"G3");
 let pol=Array(7).fill(0);
 for(let k=0;k<729;k++){
    const a=digits(k,3,6);
    if([0,1,2].every(i=>a.filter(x=>x===i).length===2))
      pol[a.filter((x,j)=>x===a[(j+1)%6]).length]++;
 }
 check(pol.join()==="24,36,18,12,0,0,0","G3 alternative");
 console.log({G3pure:pure,G3mixed:mixed,G3raw:pure+mixed,G3alternative:pol});
}
// G4. GF(16) using t^4+t+1. Check every sign mask and every colour word.
// Count the surviving numeric solutions for the two canonical patterns by direct iteration.
{
 const n=5,q=16,A=range(n),B=range(q);
 function mul(a,b){let z=0;while(b){if(b&1)z^=a;a=(a<<1)^((a&8)?19:0);b>>=1;}return z;}
 const T=B.map(x=>B.map(y=>mul(x,y)));
 for(const x of B){
    check((x===0||new Set(T[x]).size===q),"field");
    check(T[x].reduce((s,z)=>s+par(z&1),0)===(x===0?q:0),"character");
 }
 const M=A.map(j=>range(32).map(mask=>range(32).filter(s=>par(s&(31^(1<<j)))===-1)
                      .reduce((a,s)=>a+par(s&mask),0)));
 let equal=0,diff=0;
 for(let k=0;k<n**n;k++){
   let a=digits(k,n,n),o=a.reduce((p,i)=>p^(1<<i),0);
   const sums=a.map(i=>M.map(row=>row[o^(1<<i)]).reduce((a,b)=>a+b,0));
   if(sums.includes(0))continue;
   if(new Set(a).size===1){check(sums.every(x=>x===80),"equal");equal++;}
   else {check(new Set(a).size===5&&sums.every(x=>x===-16),"diff");diff++;}
 }
 let allSame=0,allDiff=0;
 for(let w=0;w<q**n;w++){
   let a=[w&15,(w>>4)&15,(w>>8)&15,(w>>12)&15,(w>>16)&15];
   let e=true,f=true;
   for(let i=0;i<n;i++){
     let u=0,v=0;
     for(let j=0;j<n;j++)if(i!==j){u^=a[j];v^=T[i^j][a[j]];}
     if(u)e=false;if(v)f=false;
   }
   if(e)allSame++;if(f)allDiff++;
 }
 const num=n**n*equal*allSame-diff*allDiff;
 check(equal===n&&diff===120&&allSame===q&&allDiff===q**3&&num===-241520,"G4");
 console.log({G4equal:equal,G4distinct:diff,G4sameSolutions:allSame,G4diffSolutions:allDiff,G4numerator:num});
}
