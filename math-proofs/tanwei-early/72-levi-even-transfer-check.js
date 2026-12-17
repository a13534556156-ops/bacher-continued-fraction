// 探微 72. GF(2^16), exhaustive check of the nontrivial empty case on C6^(4).
"use strict";
const ok=(a,b)=>{if(!a)throw Error(b);};
const P=65535,L=new Int32Array(65536),E=new Int32Array(2*P);
let t=1;
for(let i=0;i<P;i++){
  ok(i===0||t!==1,"period");E[i]=E[i+P]=t;L[t]=i;
  t=(t<<1)^((t&32768)?0x1100b:0);
}
ok(t===1&&new Set(E).size===P,"field table");
const mul=(a,b)=>a&&b?E[L[a]+L[b]]:0;
const ratio=(a,b)=>{ok(b,"divide");return a?E[L[a]+P-L[b]]:0;};
const tags=[9,112,4150,17890,34921,50741];
const cof=I=>{
  const [a,b,c]=I.map(i=>tags[i]);
  return mul(a^b,mul(a^c,b^c));
};
function rank(A){
 const m=A.length,n=A[0].length;
 let r=0;
 for(let j=0;j<n&&r<m;j++){
   let h=r;
   while(h<m&&!A[h][j])h++;
   if(h===m)continue;
   let tmp=A[r];A[r]=A[h];A[h]=tmp;
   for(let i=r+1;i<m;i++)if(A[i][j]){
     const c=ratio(A[i][j],A[r][j]);
     for(let l=j;l<n;l++)A[i][l]^=mul(A[r][l],c);
   }
   r++;
 }
 return r;
}
let tested=0,hist=Array(7).fill(0);
for(let a=0;a<6;a++)for(let b=a+1;b<6;b++){
  let rows=[];
  for(let u=0;u<6;u++)for(let v=u+1;v<6;v++)if(![a,b].includes(u)&&![a,b].includes(v))
    rows.push([cof([b,u,v]),cof([a,u,v])]);
  ok(rows.length===6&&rows.flat().every(Boolean),"cofactors");
  const patterns=Array.from({length:6},(_,i)=>rows.map(row=>{
      const arr=Array(6).fill(0);
      for(let k=0;k<4;k++)arr[(i+k)%6]=row[(i+k)&1];
      return arr;
  }));
  for(let mode=0;mode<6**6;mode++){
     const A=[];
     for(let h=mode,i=0;i<6;i++,h=Math.floor(h/6))
       A.push(patterns[i][h%6].slice());
     let R=rank(A);hist[R]++;tested++;ok(R>=4,"spurious nullity");
  }
}
function win(n,r,jump=1){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,u)=>
       +Array.from({length:r},(_,h)=>(i+h*jump)%n).includes(u)));}
ok(rank(win(6,4))===4&&rank(win(8,4))===5,"partite control");
const H=win(17,4).concat(win(17,4,4));
for(let i=0;i<17;i++)for(let j=17;j<34;j++)
  ok(H[i].filter((x,a)=>x&&H[j][a]).length<2,"tight separation");
for(let e of H){
  let Q=e.slice();
  for(let pass=0;pass<17;pass++)for(let f of H){
    if(f.filter((x,i)=>x&&Q[i]).length>=3)f.forEach((x,i)=>Q[i]|=x);
  }
  ok(Q.every(Boolean),"root closure");
}
console.log({tested,hist,rank6:rank(win(6,4)),rank8:rank(win(8,4)),rank17:rank(H)});
