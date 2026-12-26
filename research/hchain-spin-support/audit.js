// Independent replay. Run node audit.js next to bounds.csv.
'use strict'
const S = 10n**55n
const lo = (n,d) => n/d - (n%d < 0n ? 1n : 0n)
const hi = (n,d) => -lo(-n,d)
const q = (n,d=1n) => [lo(n*S,d),hi(n*S,d)]
const add = (...xs) => xs.reduce(([a,b],[c,d]) => [a+c,b+d],q(0n))
const neg = ([a,b]) => [-b,-a]
const mul = (...xs) => xs.reduce(([a,b],[c,d])=>{
  const p=[a*c,a*d,b*c,b*d]
  return [lo(p.reduce((i,j)=>i<j?i:j),S), hi(p.reduce((i,j)=>i>j?i:j),S)]
},q(1n))
function inv([a,b]) {
  if(a<=0n) throw Error('denominator')
  return [lo(S*S,b),hi(S*S,a)]
}
// Positive Poisson-tail formula for E[(r/L)^j 1(r<L)], v=2L.
// After multiplying by 256!, the omitted sum is below v^257.
// Adding it to both numerator and denominator increases their ratio.
const F=[1n]
for(let h=1;h<=256;h++) F.push(F[h-1]*BigInt(h))
function moments(v) {
  const parts=F.map((z,h)=>F[256]/z*v**BigInt(h))
  const sum=parts.reduce((x,y)=>x+y), rem=v**257n
  return j=>{
    const tail=parts.slice(j+3).reduce((x,y)=>x+y), c=F[j+2]*S, d=2n*v**BigInt(j)
    return [lo(tail*c,sum*d),hi((tail+rem)*c,(sum+rem)*d)]
  }
}
const rows = require('node:fs').readFileSync(__dirname+'/bounds.csv','utf8').trim().split(/\r?\n/).slice(1)
for(const R of [10n,15n]){
  const B=Number(2n*R-3n), k=R===10n?8:9, l=q(41n,100n)
  const A=moments(2n*R), M=moments(R), b=BigInt(B)
  const G=add(A(0),neg(mul(q(2n),A(B))),A(2*B))
  const eps=mul(q(b*b,2n*R*R),A(2*B-2),inv(G))
  const f=[[0,8n],[1,R],[k,-8n],[k+1,-R]]
  const quad=(power,c=()=>1n)=>add(...f.flatMap(([i,a])=>
    f.map(([j,d])=>mul(q(a*d*c(BigInt(i+1),BigInt(j+1)),64n),M(i+j+power)))))
  const m=mul(q(R**2n,12n),quad(2)), v=mul(q(R**4n,240n),quad(4))
  const t=mul(q(1n,6n),quad(0,(i,j)=>2n+i*j))
  const w=mul(q(R**2n,96n),add(...f.map(([i,a])=>
    mul(q(a),add(M(i+2),neg(mul(q(1n,2n**b),M(i+2+B))))))))
  const u2=mul(w,w,inv(G))
  const cap=mul(q(12n,5n*R**6n),l,l,m)
  const cost=mul(q(270n,R**5n),v,v,cap,cap)
  if(cost[1]*10n**14n>=3n*S) throw Error('cost')
  for(const n of [2n,4n,6n,8n,10n,R===10n?440n:1250n]){
    let h=q(0n), p=q(0n), z=q(0n)
    for(let a=1n;a<n;a++){
      h=add(h,q(n-a,(a*R)**6n))
      p=add(p,q(n-a,(a*R)**11n))
      for(let c=1n;c<a;c++) z=add(z,q(n-a,(a*c*(a-c))**3n*R**9n))
    }
    const D=add(q(1n),mul(q(6n),l,l,m,m,h))
    const C=add(mul(q(12n),l,l,m,t,h),mul(q(-12n),l,u2,h),
      mul(q(216n),l,l,v,v,p),mul(q(-36n),l,l,m,u2,z),
      mul(eps,add(q(n),mul(q(6n*(n-2n)),l,l,m,m,h))))
    const [low,high]=mul(C,inv(D)), units=S/10n**15n
    const lower=lo(low,units), upper=hi(high,units)
    if(upper>=0n || upper-lower!==1n) throw Error('bad interval')
    const row=[R,n,lower,upper,upper-n*500000000000000n].join(',')
    if(rows.shift()!==row) throw Error('mismatch '+row)
  }
}
if(rows.length) throw Error('unexpected extra rows')
console.log('All 12 intervals and the interblock cost passed')
