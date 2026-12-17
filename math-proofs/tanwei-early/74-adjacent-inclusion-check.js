// 探微 · 74. Direct finite homomorphism enumeration, not using local dichotomy as a pruning rule.
"use strict";
const wt=x=>{let t=0;for(;x;x&=x-1)t++;return t;};
const sets=(n,m)=>Array.from({length:1<<n},(_,i)=>i).filter(z=>wt(z)===m);
const sub=x=>{const t=[];for(let w=x;w;w&=w-1)t.push(x^(w&-w));return t;};
const ok=(b,m)=>{if(!b)throw Error(m);};
function test(n,m,N){
 const J=sets(n,m-1),X=sets(n,m), E=sets(N,m);
 const cofaces=Array.from({length:1<<N},(_,i)=>E.filter(e=>(e&i)===i));
 const B=Array(1<<n).fill(0),R=Array(1<<n).fill(0);
 let total=0,proper=0,folded=0;
 const visit=k=>{
   if(k===X.length){
     total++;
     if(new Set(X.map(x=>R[x])).size===1){folded++;return;}
     const sig=Array.from({length:n},(_,i)=>J.filter(j=>j>>i&1).reduce((s,j)=>s&B[j],(1<<N)-1));
     ok(sig.every(x=>wt(x)===1)&&new Set(sig).size===n,"non-injective element map");
     const f=x=>sig.reduce((u,v,i)=>x>>i&1?u|v:u,0);
     ok(J.every(j=>f(j)===B[j])&&X.every(x=>f(x)===R[x]),"not induced");
     proper++;return;
   }
   let x=X[k],j=sub(x), known=j.filter(t=>B[t]), used=known.map(t=>B[t]);
   if(new Set(used).size!==used.length)return;
   const options=cofaces[used.reduce((s,t)=>s|t,0)];
   for(let e of options){
     R[x]=e;
     const free=j.filter(i=>!B[i]),p=sub(e).filter(z=>!used.includes(z));
     function add(u){
       if(u===free.length){visit(k+1);return;}
       for(let v=u;v<p.length;v++){
         [p[u],p[v]]=[p[v],p[u]];B[free[u]]=p[u];
         add(u+1);B[free[u]]=0;[p[u],p[v]]=[p[v],p[u]];
       }
     }
     add(0);
   }
   R[x]=0;
 };
 visit(0);
 let expected=1;for(let i=0;i<n;i++)expected*=N-i;
 ok(proper===expected&&folded%E.length===0&&folded+proper===total,"count");
 const numColourings=folded/E.length;
 if(m%2===0)ok(numColourings===0,"even case");
 console.log({n,m,N,total,proper,folded,numColourings});
}
for(let row of [[3,2,4],[4,3,4],[4,3,5],[5,3,6],[5,4,6],[6,4,6],[6,5,6]])test(...row);