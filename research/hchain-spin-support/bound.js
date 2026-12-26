// node bound.js > bounds.csv  (Node 18+, no packages)
// Integer intervals, in units 10^-80. All quotients are directed.
'use strict'
const S = 10n ** 80n
function floor(a, b) {
  if (b <= 0n) throw Error('nonpositive denominator')
  return a/b - (a%b < 0n ? 1n : 0n)
}
const ceil = (a,b) => -floor(-a,b)
const rat = (a, b=1) => [floor(BigInt(a)*S,BigInt(b)), ceil(BigInt(a)*S,BigInt(b))]
const add = (...terms) => terms.reduce(([a,b],[c,d]) => [a+c,b+d], [0n,0n])
const sub = (x,[a,b]) => add(x,[-b,-a])
function mul(...terms) {
  return terms.reduce(([a,b],[c,d]) => {
    const ends = [a*c, a*d, b*c, b*d]
    return [floor(ends.reduce((x,y)=>x<y?x:y), S), ceil(ends.reduce((x,y)=>x>y?x:y), S)]
  }, [S,S])
}
function inv([a,b]) {
  return [floor(S*S,b), ceil(S*S,a)]
}
const sq = x => mul(x,x)
const one = rat(1), lambda = rat(41,100)

// exp(-x), x in {10,15,20,30}. Bound exp(x) first by a positive
// Taylor sum. After term 220 the remaining sum is below term 220.
function exponential(x) {
  let term = one, sum = one
  for (let j=1; j<=220; ++j) {
    term = mul(term,rat(x,j))
    sum = add(sum,term)
  }
  return inv([sum[0], sum[1]+term[1]])
}

// M[j] = integral of (r/L)^j against 4r^2 exp(-2r) from zero to L.
// Integration by parts with x=2L. No floating-point quadrature.
function moments(x) {
  const e = exponential(x), end = mul(rat(x*x,2),e)
  const M = [sub(one,mul(rat(2+2*x+x*x,2),e))]
  for (let j=1; j<=54; ++j) {
    M.push(sub(mul(rat(j+2,x),M[j-1]),end))
    if (M[j][0]<=0n || M[j][1]>=M[j-1][0]) throw Error('moment order')
  }
  return M
}
function local(R) {
  const A = moments(2*R), M = moments(R)
  const B = 2*R-3, k = R===10 ? 8 : 9
  const G = add(A[0],mul(rat(-2),A[B]),A[2*B])
  const eps = mul(rat(B*B,2*R*R), A[2*B-2], inv(G))
  // f in z=2r/R. Each term is [power, coefficient].
  const f = [[0,one],[1,rat(R,8)],[k,rat(-1)],[k+1,rat(-R,8)]]
  let m=rat(0), t=rat(0), w=rat(0), v=rat(0)
  for (const [i,a] of f) {
    w=add(w,mul(a,rat(R*R,12),sub(M[i+2],mul(rat(1,2**B),M[i+2+B]))))
    for (const [j,b] of f) {
      m=add(m,mul(a,b,rat(R*R,12),M[i+j+2]))
      v=add(v,mul(a,b,rat(R**4,240),M[i+j+4]))
      t=add(t,mul(a,b,rat(3+i+j+i*j,6),M[i+j]))
    }
  }
  const u2 = mul(sq(w),inv(G))
  for (const x of [G,eps,m,t,u2,v]) if (x[0]<=0n) throw Error('radial sign')
  return {eps,m,t,u2,v}
}

function block(R,N,{eps,m,t,u2,v}) {
  const dist = Array.from({length:N},(_,i)=>BigInt(R*i))
  let s6=rat(0), s11=rat(0), triples=rat(0)
  for (let k=1; k<N; ++k) {
    s6=add(s6,rat(N-k,dist[k]**6n))
    s11=add(s11,rat(N-k,dist[k]**11n))
    for (let j=1; j<k; ++j)
      triples=add(triples,rat(N-k,(dist[j]*dist[k-j]*dist[k])**3n))
  }
  const norm = add(one,mul(rat(6),sq(lambda),sq(m),s6))
  const pair = sub(mul(lambda,m,sub(t,mul(eps,m))),u2)
  const numerator = add(mul(rat(12),lambda,pair,s6),
                        mul(rat(216),sq(lambda),sq(v),s11),
                        mul(rat(-36),sq(lambda),m,u2,triples))
  return add(mul(rat(N),eps),mul(numerator,inv(norm)))
}
function run() {
  const U=10n**15n, unit=S/U
  console.log('R,N,shift_lo_fHa,shift_hi_fHa,energy_upper_fHa')
  for (const R of [10,15]) {
    const data = local(R)
    const cap = mul(rat(12,5*R**6),sq(lambda),data.m)
    const cross = mul(rat(270,R**5),sq(data.v),sq(cap))
    if (cross[1]>=30n*unit) throw Error('block cost')
    const big = R===10 ? 440 : 1250
    for (const N of [2,4,6,8,10,big]) {
      const [a,b] = block(R,N,data)
      const low=floor(a,unit), high=ceil(b,unit)
      if (high>=0n || high-low!==1n) throw Error('shift interval')
      // Required per-atom saving after paying 30 fHa for interblock pairs.
      const goal = N===big ? (R===10?4569820000n:573048000n)
                           : (R===10?1879000000n:281900000n)
      if (-high <= (goal+30n)*BigInt(N)) throw Error('block target')
      console.log([R,N,low,high,high-BigInt(N/2)*U].join(','))
    }
  }
}
run()
