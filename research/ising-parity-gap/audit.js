// Independent implementation. Only the final full-space row check certifies.
'use strict'
function check(size,K,p,low,high) {
  const unit=10n**18n, n=size*size, ids=[], members=[], bits=[]
  const edge=[]
  for(let i=0;i<n;i++){
    if(i%size) edge.push(3<<(i-1))
    if(i>=size) edge.push((1<<i)+(1<<(i-size)))
  }
  // Generate orbits by rotation and transpose to propose a positive vector.
  for(let s=0;s<2**n;s++){
    const w=s.toString(2).split('1').length-1
    if(w%2!==p) continue
    bits[s]=w
    if(ids[s]!==undefined) continue
    const queue=[s]
    ids[s]=members.length
    for(const x of queue){
      let r=0,f=0
      for(let i=0;i<n;i++) if(x>>i&1) {
        const row=Math.floor(i/size), col=i%size
        r+=1<<(col*size+size-1-row)
        f+=1<<(col*size+row)
      }
      for(const y of [r,f]) if(ids[y]===undefined){
        ids[y]=members.length
        queue.push(y)
      }
    }
    members.push(s)
  }
  const V=members.map(()=>unit**5n)
  const D=members.map(s=>BigInt(K*(2*bits[s]-n))*unit-low-high)
  const adj=members.map(s=>edge.map(e=>ids[s^e]))
  for(let it=0;it<600;it++) {
    const W=it<100?V:V.slice()
    for(let i=0;i<V.length;i++){
      let sum=0n
      for(const j of adj[i]) sum+=W[j]
      V[i]=it<100?2n*unit*sum/D[i]:W[i]+(2n*unit*sum-D[i]*W[i])/(unit*BigInt(4*n*K))
      if(V[i]<=0n) throw Error('nonpositive')
    }
    if(it%10!==9) continue
    if(!members.every((s,i)=>{
      let z=0n
      for(const j of adj[i]) z+=V[j]
      const delta=D[i]*V[i]-2n*unit*z
      return (delta<0n?-delta:delta)<(high-low)*V[i]
    })) continue

    // Rebuild the physical action independently on every configuration.
    const a=ids.map(i=>V[i])
    let cnt=0
    for(let x=0;x<2**n;x++) if(a[x]!==undefined){
      if(a[x]<=0n || bits[x]%2!==p) throw Error('witness')
      let y=0n
      for(let j=0;j<n;j++) for(let k=0;k<j;k++){
        if(j-k===size || (j-k===1 && j%size!==0)) y+=a[x^2**j^2**k]
      }
      const num=(BigInt(K*(2*bits[x]-n))*a[x]-2n*y)*unit
      if(!(2n*low*a[x]<num && num<2n*high*a[x])) throw Error('row')
      cnt++
    }
    if(cnt!==2**(n-1)) throw Error('count')
    return cnt
  }
  throw Error('no convergence')
}
const cases = [
  [3,1,4079349057n,327680000n],
  [4,2,176033005591n,6553600000n],
  [4,4,58830450889n,1638400000n],
  [4,6,328903058279n,6553600000n],
  [4,7,378957789767n,6553600000n]
]
const rows = require('node:fs').readFileSync(__dirname+'/intervals.csv','utf8').trim().split(/\r?\n/).slice(1)
let count = 0
for (const [L,K,num,den] of cases) {
  const [l,h,...xs] = rows.shift().split(',')
  if (+l!==L || +h!==K/2 || xs.length!==6) throw Error('instance')
  const [a,b,c,d,g,G] = xs.map(BigInt)
  if (a*den<=-num*10n**18n || b-a>2n || d-c>2n) throw Error('endpoint')
  if (g<=0n || c-b!==g || d-a!==G) throw Error('gap')
  count+=check(L,K,0,a,b)+check(L,K,1,c,d)
}
if (rows.length || count!==262656) throw Error('coverage')
console.log(count+' exact row inequalities passed')
