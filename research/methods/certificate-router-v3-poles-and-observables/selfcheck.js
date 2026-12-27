"use strict";
// Algebra-only self-check: not a Hamiltonian witness or numerical solver.
const A=(316227766017n**2n),den=5n*10n**22n; // g^2/omega
function assert(ok,m){if(!ok)throw Error(m)}
function gcd(a,b){a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a}
function frac(a,b){let d=gcd(a,b);return [String(a/d),String(b/d)]}
let uniform=[];
for(const L of [32n,504n]){
 const s=N=>-A*N*N; // denominator den*L
 const d=s(L+1n)+s(L-1n)-2n*s(L);
 assert(d===-2n*A,"charge second difference");
 assert(s(L)===-A*L*L,"half-filled shift");
 uniform.push({L:String(L),shift:frac(s(L),den*L),chargeContribution:frac(d,den*L)});
}
// SC14 rs=.6 chosen rs3 proof: all constants in common 10^12 scale.
// Old E=1496.433, old k and C from the archived independently verified R4 Gram.
// New E=31.047483647566; chosen downward a and exact b.
const k=130773167904650n,C=125766872710385n,Eold=1496433000000000n;
const a=2906070397881n,b=-7948010000000n,E=31047483647566n;
const old=K=>k*K-C-Eold,newD=K=>a*K+b-E;
const derivative=k*(b-E)+a*(C+Eold);
assert(derivative<0n,"ratio must decrease");
assert(newD(14n)>0n && newD(15n)===4595562320649n,"sector guard");
assert(old(15n)===339397645859365n,"old denominator");
assert(old(15n)*a>k*newD(15n),"K15 maximum exceeds infinity");
for(const K of [16n,17n,30n,100n,1000n])
 assert(old(K)*newD(15n)<=old(15n)*newD(K),"sample ratio order");
const ratio=frac(old(15n),36n*newD(15n)); // Coulomb scale 1/6 squared
assert(ratio.join("/") === frac(339397645859365n,165440243543364n).join("/"),"archived ratio");
const results={status:"PASS algebra-only; no new physics certification",uniform,donor:{derivativeSign:"negative",K14:String(newD(14n)),K15:String(newD(15n)),oldD15:String(old(15n)),scaledRatio:ratio}};
if(typeof console!=="undefined")console.log(JSON.stringify(results));