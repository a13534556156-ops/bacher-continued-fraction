// 探微 | 小规模独立有限检查，node check.js。只做组合反控，不替代一般证明。
"use strict";
{
function graph(n) {
 const e=Array.from({length:n},()=>Array(n).fill(false));
 function edge(x,y){if(x!==y)e[x][y]=e[y][x]=true;}
 function clique(V){for(let x of V)for(let y of V)edge(x,y);}
 return {e,edge,clique,n};
}
const seq=(n,o=0)=>Array.from({length:n},(_,i)=>i+o);
function inspect(name,g,run=true){
 const {e,n}=g,V=seq(n),nb=V.map(x=>V.filter(y=>e[x][y])),deg=nb.map(a=>a.length);
 const d=Math.min(...deg);
 if(n>=3*(d-1)||deg.some(t=>t%2===0))throw Error("outside range");
 let cuts=[];
 for(let m=1;m<(1<<n)-1;m+=2){
   if(V.every(i=>nb[i].filter(j=>((m>>i)^(m>>j))&1).length<=1))cuts.push(m);
 }
 if(cuts.length>1)throw Error("unexpected matching cuts");
 const m=cuts[0],A=m?V.filter(i=>(m>>i)&1):[],B=m?V.filter(i=>!(m>>i&1)):[];
 let Aset=new Set(A),sym=false;
 if(m&&A.length===B.length){
    let p=Array(n).fill(-1),used=new Set();
    function iso(s){
      if(s===A.length)return true;
      const i=A[s];
      for(const j of B)if(!used.has(j)&&deg[i]===deg[j]&&B.every(y=>!e[i][y]||y===j)&&A.slice(0,s).every(a=>e[i][a]===e[j][p[a]])){
        p[i]=j;used.add(j);
        if(iso(s+1))return true;
        p[i]=-1;used.delete(j);
      }
      return false;
    }
    sym=iso(0);
 }
 const stats={perm:0,constant:0,twoConstant:0,fold:0};
 if(run){
   // 先枚举逐点度相同、各跨纤维槽在本点互异的投影；不按纤维大小预剪。
   // 全图的槽奇偶只在最后检查。没有试图补齐内部边染色，故为投影数上界。
   const p=Array(n).fill(-1),used=V.map(()=>new Set());
   function visit(i){
     if(i===n){
       const f=V.map(v=>p.filter(w=>w===v).length);
       if(f.some(c=>(c-f[0])%2!==0))return;
       const h=f.filter(Boolean).length;
       if(h===n)stats.perm++;
       else if(h===1)stats.constant++;
       else if(m&&A.every(a=>p[a]===p[A[0]])&&B.every(b=>p[b]===p[B[0]]))stats.twoConstant++;
       else if(sym&&h===n/2)stats.fold++;
       else throw Error("unexpected projection "+name+":"+p);
       return;
     }
     let prev=nb[i].filter(j=>j<i);
     for(const a of V){
       if(deg[a]!==deg[i])continue;
       let ok=true;
       for(const j of prev)if(p[j]!==a){
         if(!e[a][p[j]]||used[i].has(p[j])||used[j].has(a)){ok=false;break;}
         used[i].add(p[j]);
       }
       if(ok){
         p[i]=a;
         for(const j of prev)if(p[j]!==a)used[j].add(a);
         visit(i+1);
         for(const j of prev)if(p[j]!==a)used[j].delete(a);
         p[i]=-1;
       }
       used[i].clear();
     }
   }
   visit(0);
 }
 console.log({name,d,n,cut:m?[A.length,B.length]:null,sym,stats:run?stats:null});
}
let g=graph(4);g.clique(seq(4));inspect("K4",g);
for(const p of [[8],[3,5],[4,4]]){
 let G=graph(8),o=0,F=graph(8);
 for(const l of p){for(let i=0;i<l;i++)F.edge(o+i,o+(i+1)%l);o+=l;}
 for(let i=0;i<8;i++)for(let j=0;j<i;j++)if(!F.e[i][j])G.edge(i,j);
 inspect("complement "+p,G);
}
let G=graph(10);G.clique(seq(5));G.clique(seq(5,5));for(let i=0;i<5;i++)G.edge(i,i+5);
inspect("prism",G);
let H=graph(16);H.clique(seq(7));for(let i=0;i<7;i++)H.edge(i,i+7);
for(let i=0;i<9;i++)for(let j=0;j<i;j++)
 if(!(i===8&&j===7)&&!(i<7&&[1,6].includes(i-j)))H.edge(i+7,j+7);
inspect("asymmetric",H,true);
let K=graph(16);K.clique(seq(8));K.clique(seq(8,8));
for(let [a,b]of [[0,1],[2,3],[8,10],[9,11]])K.e[a][b]=K.e[b][a]=false;
for(let i=0;i<4;i++)K.edge(i,i+8);
inspect("twisted interfaces",K);
let Q=graph(8);Q.clique(seq(8));for(let [a,b]of[[0,1],[1,2],[2,0]])Q.e[a][b]=Q.e[b][a]=false;
inspect("mixed odd degrees",Q);
}
