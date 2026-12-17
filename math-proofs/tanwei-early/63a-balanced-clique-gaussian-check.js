// #63A. Exact integers only. Q^3(P log Q)''' and q=x/(2+2x), low coefficient first.
"use strict";
function sum(...poly){
 const n=Math.max(...poly.map(e=>e.length)),a=Array(n).fill(0n);
 for(const p of poly)for(let i=0;i<p.length;i++)a[i]+=p[i];
 while(a.length>1 && !a[a.length-1])a.pop();return a;
}
function mul(...poly){return poly.reduce((a,b)=>{if(!Array.isArray(b))b=[BigInt(b)];
 const c=Array(a.length+b.length-1).fill(0n);
 for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];
 return sum(c);
},[1n]);}
const der=p=>p.length==1?[0n]:p.slice(1).map((v,i)=>v*BigInt(i+1));
function third(P,Q){
 const T=der(P),U=der(T),D=der(Q),E=der(D),F=der(E);
 return sum(mul(P,F,Q,Q),mul(-3,P,D,E,Q),mul(2,P,D,D,D),mul(3,T,E,Q,Q),mul(-3,T,D,D,Q),mul(3,U,D,Q,Q));
}
function test(){
const num=111n,den=100n;
const G=[
[[-3n*num,3n*den],[5n,-3n,1n,1n]],
[[0n,-3n*den,den],[5n,1n]],
[[num,-3n*den,2n*den],[1n,-1n]],
[[0n,0n,-3n*den],[3n,-1n]],
[[2n*num],[10n,-3n,4n,1n]],
[[num],[5n,-1n,-2n]]];
let R=sum(...G.map(([p,q],i)=>mul(third(p,q),...G.flatMap(([,q1],j)=>i===j?[]:[q1,q1,q1]))));
let B=sum(...R.map((v,i)=>mul([v],Array(i).fill(0n).concat([1n]),...Array(R.length-1-i).fill([2n,2n]))));
const sign=B.map(x=>x<0n?"-":x>0n?"+":"0").join("");
if(R.length!==32 || sign!=="+".repeat(21)+"-".repeat(11))throw Error("Descartes");
console.log({degree:R.length-1,sign,first:String(B[0]),last:String(B[B.length-1])});
}
test();
function ck(a,b,label){if(a>=b)throw Error(label);console.log(label+" OK");}
function ratio(F,G,n,m,label){
 // F^n<G^m 
 const [f,d]=F,[g,h]=G;
 ck(f**n*h**m,g**m*d**n,label);
}
ratio([125n*22n**6n,44n*31n**6n],[77n**2n*32n,62n**3n],25n,111n,"r=3,t=2");
ratio([10n**4n*20n**3n*4n,13n**8n],[15n**3n*7n,13n**4n],25n,111n,"r=4,t=2");
function exp4(u,v,a,b,label){
 // a/b < sum_{j=0..4} (u/v)^j/j!
 let s=0n,f=1n;
 for(let j=0n;j<=4n;j++){if(j>0n)f*=j;s+=24n/f*u**j*v**(4n-j);}
 ck(a*24n*v**4n,b*s,label);
}
exp4(3003n,10000n,27n,20n,"ln(1.35)<.3003");
exp4(13n,10n,18n,5n,"ln(3.6)<1.3");
