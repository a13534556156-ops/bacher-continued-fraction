/** #59 探微 | Node JS: exact rational brackets + rank checks on a finite type graph.
 * The finite toy is a consistency check only, not Gaussian or an exponent witness.
 */
"use strict";
const assert=(v,why="failed check")=>{if(!v) throw new Error(why);};
const M=10000000n, xl=1513878n,xh=1513880n, yl=3660254n,yh=3660260n;
assert((4n*xl+3n*M)**2n < 13n*M*M && 13n*M*M < (4n*xh+3n*M)**2n);
assert((2n*yl+M)**2n < 3n*M*M && 3n*M*M < (2n*yh+M)**2n);
const f=x=>5n*M*M-10n*x*M-4n*x*x;
assert(f(xh)>0);
assert(1000n*2n*xl*f(xh)**2n > 218n*16n*M**5n);
assert(1000n*2n*xh*f(xl)**2n < 219n*16n*M**5n);
assert(1000n*yl*(2n*M+yl)*(M-yh)**2n>348n*M**4n);
assert(1000n*yh*(2n*M+yh)*(M-yl)**2n<349n*M**4n);
assert(349n**2n*16n<9n*218n*1000n && 219n*4n**5n<1000n*3n**5n);
assert((81n*1000n)**100n*3n**126n > (256n*219n)**100n*4n**126n);
assert(8n**100n*2n**118n < 5n**100n*3n**118n);
const x=(Math.sqrt(13)-3)/4,y=(Math.sqrt(3)-1)/2,D5=2*x*(1.25-2.5*x-x*x)**2,D4=y*(2+y)*(1-y)**2;
const b=.75,I=-Math.log(b)/2,a=Math.log(b**4/D5)/4,eta=a/(2*a+I);
console.log({D4,D5,I,a,eta,c:(4-eta)/(2-eta),gamma:Math.log(b**3/D4)/2-a,degreeExponent:a/(a+I)});
const rels=[];
for(let t=0;t<3**5;t++){
  let c=Array.from({length:5},(_,i)=>Math.floor(t/3**i)%3-1);
  if(c.find(z=>z)!==1 || c[0]+c[2]!==c[4] || c[1]+c[3]!==c[4])continue;
  rels.push(c);
}
assert(rels.length===8 && rels.filter(c=>c[4]!==0).length===4);
// Three colored copies of vectors with two entries of each of -1,0,1.
// Along an edge each of the six different ordered pairs occurs exactly once.
function row(w,rem){
  if(!rem.some(x=>x))return [w];
  let ret=[];
  for(let i=0;i<3;i++)if(rem[i]){
    let t=rem.slice();t[i]--;ret.push(...row(w.concat(i-1),t));
  }
  return ret;
}
let V=row([],[2,2,2]),n=V.length;assert(n===90);
const good=(u,v)=>!u.some((x,i)=>x===v[i]) && new Set(u.map((x,i)=>3*x+v[i])).size===6;
let adj=V.map(u=>V.map((v,i)=>good(u,v)?i:-1).filter(i=>i>=0));
for(let i=0;i<n;i++){
  assert(adj[i].length===8);
  for(let j of adj[i]){
    let k=adj[i].filter(t=>adj[j].includes(t));assert(k.length===1);
    assert(V[i].every((x,r)=>x+V[j][r]+V[k[0]][r]===0));
  }
}
const tags=[[1,0],[0,1],[1,0],[0,1],[-1,-1]];
const zero=v=>v.every(x=>x===0);
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function rankFive(w){
  let basis=[],rels=[];
  for(let i=0;i<5;i++){
    let v=V[w[i]].concat(tags[i],Array.from({length:5},(_,t)=>+(t===i)));
    for(let [j,u] of basis){
      let a=v[j],b=u[j];if(!a)continue;
      v=v.map((x,t)=>x*b-a*u[t]);assert(v.every(Number.isSafeInteger));
      let g=v.reduce(gcd,0);if(g>1)v=v.map(x=>x/g);
    }
    let j=v.findIndex(x=>x!==0);
    assert(j!==-1);
    if(j>=8)rels.push(v.slice(8));else basis.push([j,v]);
  }
  return [basis.length,rels];
}
let ans={low:0,unit:0,large:0,full:0}, examples={};
function check(w){
  let [r,rr]=rankFive(w),key;
  assert(r>=2 && r<=5);
  if(r<=3){assert(w[0]===w[2] || w[1]===w[3]);key="low";}
  if(r===4){
    let c=rr[0];assert(c.reduce(gcd,0)===1);
    if(c.some(x=>Math.abs(x)>1)){
      let j=c.findIndex(x=>Math.abs(x)>1);assert(c.some(x=>x%c[j]!==0));key="large";
    }else{
      assert(c[4]!==0);
      let t=c.map((x,i)=>x?i:-1).filter(i=>i>=0);
      assert(t.length===3 && t.some(i=>t.includes((i+1)%5) && t.includes((i+2)%5)));
      key="unit";
    }
  }
  if(r===5)key="full";
  if(!examples[key])examples[key]=[w,rr];ans[key]++;
}
function enumerate(w){
  if(w.length===5){if(adj[w[4]].includes(w[0]))check(w);return;}
  for(let j of adj[w.at(-1)])enumerate(w.concat(j));
}
enumerate([0]); // by transitivity on V; 30 proper colorings all equivalent by role and position.
assert(ans.low===120 && ans.unit===184 && ans.large===0 && ans.full===96);
console.log({V:n*3,degree:16,closedAtFixedStartAndColors:ans,examples,totalC5:30*n*Object.values(ans).reduce((x,y)=>x+y,0)});
