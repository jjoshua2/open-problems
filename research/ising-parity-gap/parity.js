// node parity.js > intervals.csv. Totals in units of 10^-18 (Pauli convention).
'use strict'
const scale = 10n ** 18n
function sector(L, h2, parity) {
  const n = L * L, N = 1 << n
  const ids = new Int32Array(N).fill(-1), reps = [], diag = [], bonds = []
  const wt = x => x ? 1 + wt(x & (x - 1)) : 0
  const bit = (x, y) => 1 << (L * y + x)
  for (let y = 0; y < L; ++y) for (let x = 0; x < L; ++x) {
    if (x) bonds.push(bit(x,y) | bit(x-1,y))
    if (y) bonds.push(bit(x,y) | bit(x,y-1))
  }
  if (bonds.length !== 2*L*(L-1)) throw Error('bonds')
  for (let r = 0; r < N; ++r) {
    const w = wt(r)
    if (w % 2 !== parity || ids[r] >= 0) continue
    for (let g = 0; g < 8; ++g) {
      let z = 0
      for (let i = 0; i < n; ++i) if (r & (1 << i)) {
        let x = i % L, y = Math.floor(i / L)
        if (g & 1) x = L-1-x
        if (g & 2) y = L-1-y
        z |= (g & 4) ? bit(y,x) : bit(x,y)
      }
      if (ids[z]!==-1 && ids[z]!==reps.length) throw Error('orbit')
      ids[z] = reps.length
    }
    reps.push(r)
    diag.push(BigInt(h2 * (n - w)))
  }
  // A = h*n*I - H after global Hadamard rotation. Preserve multiplicities.
  const next = reps.map(r => bonds.map(b => ids[r ^ b]))
  if (next.some(row => row.includes(-1))) throw Error('sector')
  const m = reps.length, shift = BigInt(n*h2)
  let v = Array(m).fill(1n << 160n), u = Array(m)
  for (let t = 1; t <= 4000; ++t) {
    let max = 0n
    for (let i = 0; i < m; ++i) {
      let z = diag[i] * v[i]
      for (const j of next[i]) z += v[j]
      u[i] = z
      if (z > max) max = z
    }
    if (t % 32 === 0) {
      let lo = 0n, hi = 0n
      for (let i = 0; i < m; ++i) {
        if (v[i]<=0n) throw Error('nonpositive witness')
        const a = u[i]*scale/v[i], b = (u[i]*scale + v[i]-1n)/v[i]
        if (!i || a < lo) lo = a
        if (!i || b > hi) hi = b
      }
      if (hi-lo <= 2n) return [shift*scale/2n-hi, shift*scale/2n-lo]
      const cut = BigInt(Math.max(0, max.toString(2).length - 160))
      for (let i = 0; i < m; ++i) u[i] = 1n + (u[i] >> cut)
    }
    const tmp = v
    v = u
    u = tmp
  }
  throw Error('did not converge')
}
console.log('L,h,even_lo,even_hi,odd_lo,odd_hi,gap_lo,gap_hi')
for (const [L,h2] of [[3,1],[4,2],[4,4],[4,6],[4,7]]) {
  const [a,b] = sector(L,h2,0), [c,d] = sector(L,h2,1)
  if (b>=c) throw Error('parity')
  console.log([L,h2/2,a,b,c,d,c-b,d-a].join(','))
}
