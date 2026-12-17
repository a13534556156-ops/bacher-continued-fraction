console.log(JSON.stringify(
/** 探微 | 58, 58A finite consistency tests. Plain Node, no dependencies. 
 * These tests do not replace the proofs for unbounded k and m.
 */
(function(){
function check(v,label) { if(!v) throw Error(label) }
function trace(G,j) {
  let n=G.length,ans=0
  for(let a=0;a<n;a++){
    let v=Array(n).fill(0);v[a]=1
    for(let k=0;k<j;k++){
      let w=Array(n).fill(0)
      for(let i=0;i<n;i++) if(v[i]) for(const x of G[i])w[x]+=v[i]
      v=w
    }
    ans+=v[a]
  }
  check(Number.isSafeInteger(ans),'walk size')
  return ans
}
function fiber() {
  // Bow tie: 012 and 034. A projected triangle followed by one out-and-back.
  const tag=(x,y)=>x===y?-1:(x<3&&y<3?0:((x===0||x>=3)&&(y===0||y>=3)?1:-1))
  let H=Array.from({length:5},(_,i)=>[0,1,2,3,4].filter(j=>tag(i,j)>=0))
  let cases=0
  for(let r of [2,3,4]){
    let n=5*r*r, G=Array.from({length:n},()=>[])
    const at=i=>Math.floor(i/(r*r)),value=(i,t)=>Math.floor(i/(r**t))%r
    for(let i=0;i<n;i++)for(let j=0;j<n;j++){
      let t=tag(at(i),at(j))
      if(t>=0 && value(i,t)===value(j,t)) G[i].push(j)
    }
    for(let j=3;j<=8;j++){
      let lhs=trace(G,j),rhs=r**j*(trace(H,j)+(r-1)*2*(2**j+2*(-1)**j))
      check(lhs===rhs,'lift '+[r,j,lhs,rhs])
      cases++
    }
    let total=0
    let base=[0,1,2,0,3]
    function count(i,prev,start){
      if(i===5){if(G[prev].includes(start))total++;return}
      for(let t=0;t<r*r;t++){
        let z=base[i]*r*r+t
        if(!i||G[prev].includes(z))count(i+1,z,i===0?z:start)
      }
    }
    count(0,-1,-1)
    check(total===r**5,'repeated base vertex')
  }
  return cases
}
function rank3(M){
  let A=M.map(r=>r.slice()),h=A.length,l=A[0].length,j=0
  for(let x=0;x<l && j<h;x++){
    let p=j
    while(p<h&&!A[p][x])p++
    if(p===h)continue
    ;[A[p],A[j]]=[A[j],A[p]]
    if(A[j][x]===2)A[j]=A[j].map(x=>x*2%3)
    for(let i=j+1;i<h;i++)if(A[i][x]){
      let b=A[i][x]
      for(let y=x;y<l;y++)A[i][y]=(A[i][y]+6-b*A[j][y])%3
    }
    j++
  }
  return j
}
function five(){
  let V=Array.from({length:5},(_,i)=>Array.from({length:5},(_,j)=>i===j?2:1))
  for(let u=1;u<32;u++){
    let v=V.filter((_,i)=>u>>i&1)
    check(rank3(v)===Math.min(4,v.length),'rank of minor signs')
  }
  let count=0
  for(let i=0;i<32;i++){
    let w=V.map((_,j)=>1+(i>>j&1))
    if(w.reduce((a,b)=>a+b,0)%3)continue
    check(V.some(v=>v.every((x,j)=>x===w[j])||v.every((x,j)=>x+w[j]===3)),'missing sign')
    count++
  }
  check(count===10,'sign count')
}
function subspaces(k){
  // E maps bijectively to F3^(2k) on its first 2k coordinates.
  // List each subspace exactly once as the row-space of an RREF matrix.
  let L=2*k,znum=2*(4**k-1),zden=3*4**k, vectors=[]
  for(let i=0;i<(1<<L);i++){
    let u=Array.from({length:L},(_,j)=>1+(i>>j&1))
    if(u.reduce((a,b)=>a+b,0)%3)vectors.push(u)
  }
  let stats=[]
  for(let d=0;d<=L;d++){
    let count=0,max=0
    for(let mask=0;mask<(1<<L);mask++){
      let P=Array.from({length:L},(_,j)=>j).filter(j=>mask>>j&1)
      if(P.length!==d)continue
      let Q=Array.from({length:L},(_,j)=>j).filter(j=>!(mask>>j&1))
      let free=[]
      for(let i of P)for(let j of Q)if(i<j)free.push([i,j])
      let M=Array.from({length:L},()=>Array(L).fill(0))
      for(let index=0;index<3**free.length;index++){
        let v=index
        for(let [i,j]of free){M[i][j]=v%3;v=Math.floor(v/3)}
        let ok=0
        scan:for(let u of vectors){
          for(let j of Q){
            let w=0
            for(let i of P)w+=M[i][j]*u[i]
            if(w%3!==u[j])continue scan
          }
          ok++
        }
        max=Math.max(ok,max);count++
      }
    }
    let s=Math.max(0,d-k)
    check(BigInt(max)**BigInt(k)*BigInt(zden)**BigInt(s)<=
      (2n**BigInt(d*k))*BigInt(znum)**BigInt(s),'full support '+k+'/'+d)
    stats.push([count,max])
  }
  check(stats[L][1]===(2**(L+1)-2)/3,'zero-sum column count')
  return stats
}
function packets(){
  let P=[]
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j)P.push([i,j,3-i-j])
  let labels=[],max={},parts=0,cases=0
  function part(b){
    if(labels.length!==5){
      for(let i=0;i<=b;i++){
        labels.push(i);part(Math.max(i+1,b));labels.pop()
      }
      return
    }
    parts++
    let u=labels.filter((x,i)=>x!==labels[(i+1)%5]).length
    if(!u)return
    let key=b+'/'+u,M=0,roles=[],perm=[P[0]]
    function assign(i){
      if(i<5){
        for(let p of labels.indexOf(labels[i])===i?[P[0]]:P){
          if(i && labels[i-1]===labels[i] && roles[i-1][1]!==p[0])continue
          roles.push(p);assign(i+1);roles.pop()
        }
        return
      }
      if(labels[4]===labels[0] && roles[4][1]!==roles[0][0])return
      let ok=0
      function evaluate(){
        if(perm.length<b){
          for(let p of P){perm.push(p);evaluate();perm.pop()}
          return
        }
        for(let k=0;k<5;k++){
          let j=(k+1)%5
          if(perm[labels[k]][roles[k][1]]!==perm[labels[j]][roles[j][0]])return
        }
        ok++
      }
      evaluate();cases++
      M=Math.max(M,ok)
    }
    assign(0)
    max[key]=Math.max(max[key]||0,M)
    let den=6**(b-1)
    check(M*3**(b-1)<=den,'tree')
    if(key==='3/3') check(M*18<=den,'3/3')
    if(key==='4/4') check(M*72<=den,'4/4')
    if(key==='4/5') check(M*108<=den,'4/5')
    if(key==='5/5') check(M*6**5===30*den,'5/5')
  }
  part(0)
  check(parts===52,'partitions')
  return {parts,cases,numeratorsOver6powBminus1:max}
}
five()
const n=5,a=Math.log(8/5)/2,eta=a/(2*a+Math.log(3/2)),theta=Math.log(16/5)/Math.log(3)/3
return {fiberCases:fiber(),subspaces:[subspaces(2),subspaces(3)],packets:packets(),
 bounds:[15/7,(4*Math.log(15)-Math.log(2))/(2*Math.log(15)-Math.log(2)),(4+3*theta)/(2+theta),(n-1-eta)/(2-eta),11/5]}
})()
))
