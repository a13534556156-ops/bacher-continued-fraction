// 探微 #88 independent support-plane audit; Node >=16; exact BigInt intervals.
// Computes two order-one determinants from the 24-point entropy formulas,
// without using any 32-point entropy differences or tiny Cramer coefficients.
(()=>{
"use strict";
function ok(b){if(!b)throw Error("audit");}
const m=100000000n, p=74830195n, q=22122546n,t=m-p-q, B=10n**18n;
const plus=(...terms)=>terms.reduce(([x,y],[u,v])=>[x+u,y+v],[0n,0n]);
const mul=([a,b],k)=>k<0n?[k*b,k*a]:[k*a,k*b];
const minus=(a,b)=>plus(a,mul(b,-1n));
const unit=k=>[B*k,B*k];
const prod=([a,b],[c,d])=>{
 const v=[a*c,a*d,b*c,b*d].sort((x,y)=>x<y?-1:x>y?1:0);
 return [v[0],v[3]];
};
// ln(1/y) for y in [1/2,1] uses 22 terms; 3*(1/3)^45<1e-18.
ok(3n*B<3n**45n);
function lns(a,b){
 let v=0n;for(let j=1n;j<=43n;j+=2n)v+=2n*B*(b-a)**j/(j*(b+a)**j);
 return [v,v+23n];
}
const ln2=lns(1n,2n);
function L(x) { // -log2(x/m), x is integral
 ok(x>0n&&x<=m);let k=0n;while(2n*x<m){k++;x*=2n;}
 let [a,b]=lns(x,m);
 return plus(unit(k),[B*a/ln2[1],B*b/ln2[0]+1n]);
}
function prob(x) {const v=mul(L(x),x);return [v[0]/m,v[1]/m+1n];}
const H=x=>plus(prob(x),prob(m-x)), dH=x=>minus(L(x),L(m-x));
const b=minus(plus(prob(p),prob(t)),prob(m-q));
const bp=minus(L(p),L(t)),bq=minus(L(m-q),L(t));
const pair=minus(unit(3n),mul(b,2n));
const z=[minus(unit(2n),b),plus(pair,H(p),unit(0n).map(()=>-B*p/m)),pair,plus(pair,H(t)),plus(pair,H(q))];
const xp=[unit(0n),minus(dH(p),unit(1n)),unit(0n),mul(dH(t),-1n),unit(0n)].map((s,i)=>minus(s,mul(bp,i?2n:1n)));
const xq=[unit(0n),unit(0n),unit(0n),mul(dH(t),-1n),dH(q)].map((s,i)=>minus(s,mul(bq,i?2n:1n)));
const w=[1n,2n,1n,2n,2n].map(unit),u=[1n,1n,2n,2n,2n].map(unit),e=[1n,1n,1n,1n,1n].map(unit);
function det(a) {
 if(!a.length)return [1n,1n];
 return plus(...a.map((v,j)=>mul(prod(v[0],det(a.filter((_,i)=>i!==j).map(v=>v.slice(1)))),j%2?-1n:1n)));
}
const [x,y]=[u,e].map(v=>det([z,xp,xq,w,v]));
const unit5=B**5n;
ok(x[0]*1000n > -953n*unit5 && x[1]*1000n < -952n*unit5);
ok(y[0]*1000n > 823n*unit5 && y[1]*1000n < 824n*unit5);
const report={D_u:x.map(v=>String(v*1000000n/unit5)),D_e:y.map(v=>String(v*1000000n/unit5)),unit:"1e-6, truncation toward zero"};
console.log(JSON.stringify(report));return report;
})();
