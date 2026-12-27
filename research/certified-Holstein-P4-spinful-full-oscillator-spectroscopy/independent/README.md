# Independent FULL PASS: P4 signed spinful Holstein spectroscopy
Actual official live blob df64642fe15619252f1adb2942a7502f4156b4dc equals immutable blob fetched from quantum-many-body-leaderboard/quantum-many-body-leaderboard data/Holstein/chain_4_P_e4_w4_g2.json. P periodic chain4, t=1,w=4,g=2, spinless=false, N_up=N_dn=2, no U. Prior independent exact proof research/certified-Holstein-P4-spinful-signed-full-oscillator-interval/independent/README.md blob 0ef3a24f8fd832509989dcf3ba7ef7cb635c8d41, physical U0=−10.291705981569, inherited convention verified. CP-AFQMC projected result not premise. Author candidate /agent_notes/holstein_signed_P4_gap_20261227.md.
## Independent construction
Fourier basis four sites, electronic momenta 0..3 energies (−2,0,2,0), momentum conservation modulo4; density coupling −g/sqrt4=−1 on c†_{k−p} c_k b†_p plus adjoint. Uniform p0 independent 4(b0†−1)(b0−1)−4; coherent ground exact−4, next ladder +4. Relative p1,2,3 modes exact. Constructed separately full eight-spin-orbital bit masks by popcount, globally sorted list literal annihilation position and ordered insertion position, momentum from occupied orbital indices plus x+2y+3z. Only phonon creation terms generated, literal adjoints installed. All sign counts, dimensions:
[
  {
    "nu": 2,
    "K": 0,
    "n": 504,
    "c": 2544,
    "p": 852,
    "neg": 1692,
    "deleted": {
      "em": 57,
      "a": 9,
      "b": 3,
      "ph": [
        0,
        0,
        0
      ],
      "rank": 0,
      "diag": -4,
      "occ": [
        0,
        3,
        4,
        5
      ]
    }
  },
  {
    "nu": 2,
    "K": 1,
    "n": 504,
    "c": 2496,
    "p": 828,
    "neg": 1668,
    "deleted": null
  },
  {
    "nu": 2,
    "K": 2,
    "n": 504,
    "c": 2544,
    "p": 852,
    "neg": 1692,
    "deleted": {
      "em": 51,
      "a": 3,
      "b": 3,
      "ph": [
        0,
        0,
        0
      ],
      "rank": 0,
      "diag": -4,
      "occ": [
        0,
        1,
        4,
        5
      ]
    }
  },
  {
    "nu": 2,
    "K": 3,
    "n": 504,
    "c": 2496,
    "p": 828,
    "neg": 1668,
    "deleted": null
  },
  {
    "nu": 3,
    "K": 0,
    "n": 224,
    "c": 840,
    "p": 140,
    "neg": 700,
    "deleted": {
      "em": 27,
      "a": 11,
      "b": 1,
      "ph": [
        0,
        0,
        0
      ],
      "rank": 0,
      "diag": -4,
      "occ": [
        0,
        1,
        3,
        4
      ]
    }
  },
  {
    "nu": 3,
    "K": 1,
    "n": 224,
    "c": 840,
    "p": 140,
    "neg": 700,
    "deleted": null
  },
  {
    "nu": 3,
    "K": 2,
    "n": 224,
    "c": 840,
    "p": 140,
    "neg": 700,
    "deleted": null
  },
  {
    "nu": 3,
    "K": 3,
    "n": 224,
    "c": 840,
    "p": 140,
    "neg": 700,
    "deleted": null
  }
]
Each deletion actual specified vacuum determinant and exactly one coordinate in named momentum sector. Orthogonal Fock metric M!/prod n_j!; checked g_upper*n_created=g_lower each link, literal exact signed double cross in integer H; frozen q vectors read independently from author note. No boundary shift physical trial.
[
  {
    "N": "40319999953165126422846",
    "H": "-411337695824062469194464",
    "upper": "-10201827785264",
    "count": 8640,
    "creation": 8640,
    "positive": 2880,
    "negative": 5760
  },
  {
    "N": "40319999960312139086590",
    "H": "-365307313393213134696904",
    "upper": "-9060201233948",
    "count": 2880,
    "creation": 2880,
    "positive": 480,
    "negative": 2400
  }
]
## Full oscillator
Fixed rank r H_rr>=4r−4 in both populations (separately occupied one-body minima). Site-occupation coupling vectors diagonal; relative Parseval norm squared g²(Σ_i n_i²−N²/4)≤16 balanced (max Σ n²=8) and ≤8 in 3+1 (one double,max Σ n²=6). Rotate three boson modes at each density eigenconfig, raising norm² from rank r to r+1 ≤C(r+1), C=16 or8. Allocate d_{r+1}=4r: 2B_r x_r x_{r+1} ≤d_{r+1} x_{r+1}²+C(r+1)x_r²/d_{r+1}. For r≥6 residual −L_rel−C(r+1)/(4r), ratio max7/6. At all strongest effective poles including residual-strengthened, strict: balanced −L_rel≥6.149,C·7/24=14/3; 3+1 −L_rel≥4.499,C·7/24=7/3. Boundary rank5 correction 24/5 or12/5, exterior d6 exactly once. Finite-support form core dense, relative creation infinitesimally number-form bounded and H≥cNphon−C for c>0, compact resolvent. Codim-one hyperplane in full relative sector from deleting one P-coordinate, independent of actual wavefunction; minmax at most one eigenvalue below compression pole.
## Independent exact PSD
Literal matrix and independently generated triangular numerical proposal, scale Q=1e6, Q²=1e12. Every product and accumulating sum exact integer safe, exact BigInt diagonals, independent binary-search radical intervals, symmetric row residual and guard. H_eff≥(L_rel+.001)−resid/Q², exterior passes strengthened pole. All original 10 factors exactly reproduced:
[
  {
    "nu": 2,
    "K": 0,
    "Lm": -6150,
    "del": 5,
    "reverse": false,
    "n": 503,
    "max": 418571706,
    "row": 288,
    "pass": true,
    "physicalLower12": "-10149418571706"
  },
  {
    "nu": 2,
    "K": 1,
    "Lm": -6150,
    "del": -1,
    "reverse": false,
    "n": 504,
    "max": 433345382,
    "row": 302,
    "pass": true,
    "physicalLower12": "-10149433345382"
  },
  {
    "nu": 2,
    "K": 3,
    "Lm": -6150,
    "del": -1,
    "reverse": false,
    "n": 504,
    "max": 432618312,
    "row": 258,
    "pass": true,
    "physicalLower12": "-10149432618312"
  },
  {
    "nu": 2,
    "K": 2,
    "Lm": -6150,
    "del": 0,
    "reverse": false,
    "n": 503,
    "max": 432694577,
    "row": 297,
    "pass": true,
    "physicalLower12": "-10149432694577"
  },
  {
    "nu": 2,
    "K": 2,
    "Lm": -6204,
    "del": -1,
    "reverse": false,
    "n": 504,
    "max": 420976992,
    "row": 243,
    "pass": true,
    "physicalLower12": "-10203420976992"
  },
  {
    "nu": 3,
    "K": 0,
    "Lm": -5062,
    "del": -1,
    "reverse": false,
    "n": 224,
    "max": 183275624,
    "row": 131,
    "pass": true,
    "physicalLower12": "-9061183275624"
  },
  {
    "nu": 3,
    "K": 0,
    "Lm": -4500,
    "del": 1,
    "reverse": false,
    "n": 223,
    "max": 192145966,
    "row": 119,
    "pass": true,
    "physicalLower12": "-8499192145966"
  },
  {
    "nu": 3,
    "K": 1,
    "Lm": -4500,
    "del": -1,
    "reverse": false,
    "n": 224,
    "max": 188961869,
    "row": 141,
    "pass": true,
    "physicalLower12": "-8499188961869"
  },
  {
    "nu": 3,
    "K": 2,
    "Lm": -4500,
    "del": -1,
    "reverse": false,
    "n": 224,
    "max": 188286071,
    "row": 114,
    "pass": true,
    "physicalLower12": "-8499188286071"
  },
  {
    "nu": 3,
    "K": 3,
    "Lm": -4500,
    "del": -1,
    "reverse": false,
    "n": 224,
    "max": 185765146,
    "row": 128,
    "pass": true,
    "physicalLower12": "-8499185765146"
  }
]
Numerical controls K2 Lrel=−6.203/−6.202 with .001 reserve fail proposal at pivot371, not exact infeasibility. Prior K0 lower residual reproduced; alternate reverse order factor positives:
[
  {
    "pass": false,
    "failedAt": 371,
    "pivot": -3.590117695911175
  },
  {
    "pass": false,
    "failedAt": 371,
    "pivot": -64.04645013827044
  },
  {
    "nu": 2,
    "K": 0,
    "Lm": -6294,
    "del": -1,
    "reverse": false,
    "n": 504,
    "max": 418336747,
    "row": 283,
    "pass": true,
    "physicalLower12": "-10293418336747"
  },
  {
    "nu": 2,
    "K": 2,
    "Lm": -6204,
    "del": -1,
    "reverse": true,
    "n": 504,
    "max": 282039047,
    "row": 336,
    "pass": true,
    "physicalLower12": "-10203282039047"
  },
  {
    "nu": 3,
    "K": 0,
    "Lm": -5062,
    "del": -1,
    "reverse": true,
    "n": 224,
    "max": 123464135,
    "row": 159,
    "pass": true,
    "physicalLower12": "-9061123464135"
  }
]
Additional reverse K0:
{
  "nu": 2,
  "K": 0,
  "Lm": -6294,
  "del": -1,
  "reverse": true,
  "n": 504,
  "max": 286019729,
  "row": 355,
  "pass": true,
  "physicalLower12": "-10293286019729"
}
Reverse independent floors K0 −10.293286019729, K2 −10.203282039047, Mz1 K0 −9.061123464135. All same strict exact exterior tests. Preserve author bounds as valid, these strengthen gap intervals.
## State/spin and gaps
Balanced K0 U0=−10.291705981569 < K2 new L2=−10.203282039047; K2 U2=−10.201827785264 <−10.150. K0/K2 codim1 compressions and K1/K3 full all ≥−10.150. Uniform +4 ladder above −6.293418 (and stronger bound), exactly two low levels ordered: unique balanced K0 ground and unique K2 first excited, first gap [0.088423942522,0.091458234465] strongest independent L0. Author original [0.088285004577,0.091590551483] valid. SU2 commutes (kinetic/density, no spin-dependent coupling); every integer spin S≥1 irrep in balanced Mz0 includes Mz1. Complete square locally −g² n_i²/ω=−n_i², sum bound−6 in 3+1,T≥−4, any S≥1 E≥−10. Both actual low states strictly below−10, hence singlets and unique across full fixed-N magnetic. Fully polarized 4+0 all orbitals filled,T=0,each n_i=1, exact min−4, all S2 irreps appear there. Mz1 lowest K0 explicit Utrip−9.060201233948 <−8.5, principal compression and all other momentum sectors above−8.5, uniform excited ladder above−5.061..., no influence. Unique lowest Mz1 below−4 ⇒ S1, unique lowest triplet multiplet (three magnetic weights). Lowest triplet gap [1.230582517434,1.233084785781], original author [1.230522705945,1.233217102799] valid. K0 and K2 physical translation +1/−1. No further ordering, phase, TDL or spin identity beyond these results, no public or registry changes.
## Replay
Independent literal code and exactPSD below; original five-rank cases as listed, reversed cases as listed; qTrial basis M8 with qK2 and qT arrays exactly in author note.
```js
function litBasis(M,K,nu,nd) {
 const pop=m=>{let a=0;for(;m;m>>=1)a+=m&1;return a},list=m=>Array.from({length:8},(_,i)=>i).filter(i=>m>>i&1),A=Array.from({length:16},(_,i)=>i).filter(m=>pop(m)===nu),B=Array.from({length:16},(_,i)=>i).filter(m=>pop(m)===nd),states=[],ix=new Map,key=(em,x)=>[em,...x].join("/"),ener=[-2,0,2,0];
 for(let rank=0;rank<=M;rank++)for(let x=0;x<=rank;x++)for(let y=0;y<=rank-x;y++){let z=rank-x-y,ph=[x,y,z];for(let a of A)for(let b of B){let em=a|b<<4,occ=list(em),mom=occ.reduce((s,k)=>s+k%4,0)+x+2*y+3*z;if(mom%4!==K)continue;let i=states.length;ix.set(key(em,ph),i);states.push({em,a,b,ph,rank,diag:4*rank+occ.reduce((s,k)=>s+ener[k%4],0),occ});}}
 let rows=states.map(()=>new Map),creation=0,negative=0,positive=0;
 for(let i=0;i<states.length;i++){let s=states[i];if(s.rank===M)continue;for(let pos=0;pos<s.occ.length;pos++){let src=s.occ[pos],k=src%4,spin=src-k,rem=s.occ.filter((_,idx)=>idx!==pos);for(let q=1;q<=3;q++){let dst=spin+(k-q+4)%4;if(rem.includes(dst))continue;let insert=rem.filter(x=>x<dst).length,sign=-( (pos+insert)%2 ? -1:1),occ=[...rem.slice(0,insert),dst,...rem.slice(insert)],em=occ.reduce((k,j)=>k|(1<<j),0),ph=s.ph.slice();ph[q-1]++;let j=ix.get(key(em,ph));if(j===undefined)throw Error("closure");if(rows[i].has(j)||rows[j].has(i))throw Error("duplicate");rows[i].set(j,{sign,n:ph[q-1]});rows[j].set(i,{sign,n:ph[q-1]});creation++;if(sign>0)positive++;else negative++;}}}
 return {M,K,nu,nd,states,rows,n:states.length,creation,negative,positive}
}
function qTrial(b,coeff){let q=coeff.map(BigInt);if(q.length!==b.n)throw Error("length");let fact=[1n];for(let j=1;j<=b.M;j++)fact.push(fact[j-1]*BigInt(j));let metric=b.states.map(s=>fact[b.M]/s.ph.reduce((p,v)=>p*fact[v],1n)),N=0n,H=0n,count=0;for(let i=0;i<b.n;i++){N+=q[i]*q[i]*metric[i];H+=q[i]*q[i]*metric[i]*BigInt(b.states[i].diag-4);for(let [j,{sign,n}] of b.rows[i])if(b.states[j].rank===b.states[i].rank+1){if(metric[j]*BigInt(n)!==metric[i])throw Error("metric");H+=2n*BigInt(sign)*metric[i]*q[i]*q[j];count++;}}
 let upper=H*10n**12n/N+(H>0n&&H*10n**12n%N?1n:0n);return {N:String(N),H:String(H),upper:String(upper),count,creation:b.creation,positive:b.positive,negative:b.negative}
}
function exactPSD(b,Lm,del=-1,reverse=false) {
 const Q=1000000,Q2=1000000000000,eps=1,guard=1000000000;
 const ids=Array.from({length:b.n},(_,i)=>i).filter(i=>i!==del);if(reverse)ids.reverse();const n=ids.length;
 let factor=new Float64Array(n*n),A=new Float64Array(n*n),scaleShift=b.nu===2?24/5:12/5;
 for(let i=0;i<n;i++){let si=b.states[ids[i]];A[i*n+i]=si.diag-(si.rank===5?scaleShift:0)-(Lm+1)/1000;for(let j=0;j<i;j++){let x=b.rows[ids[i]].get(ids[j]);if(x){let v=x.sign*Math.sqrt(x.n);A[i*n+j]=A[j*n+i]=v;}}}
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let s=A[i*n+j];for(let k=0;k<j;k++)s-=factor[i*n+k]*factor[j*n+k];if(i===j){if(!(s>0))return {pass:false,failedAt:i,pivot:s};factor[i*n+j]=Math.sqrt(s);}else factor[i*n+j]=s/factor[j*n+j];}
 let Z=Int32Array.from(factor,x=>{let v=Math.round(Q*x);if(!Number.isSafeInteger(v)||Math.abs(v)>=2147483648)throw Error("factor");return v;});
 let residual=Array(n).fill(0),sq=new Map,rootBound=x=>{let l=0n,h=1n<<BigInt(Math.ceil(x.toString(2).length/2)+1);while(h-l>1n){let m=(h+l)/2n;if(m*m<=x)l=m;else h=m}return [l,l*l===x?l:l+1n]};
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let s=0;for(let k=0;k<=j;k++){const v=Z[i*n+k]*Z[j*n+k];if(!Number.isSafeInteger(v)||!Number.isSafeInteger(s+v))throw Error("dot");s+=v}let lo=0,hi=0;if(i===j){let si=b.states[ids[i]],v=BigInt(si.diag)*BigInt(Q2)-BigInt(Lm+eps)*1000000000n;if(si.rank===5)v-=BigInt(b.nu===2?24:12)*BigInt(Q2)/5n;lo=hi=Number(v);if(BigInt(lo)!==v)throw Error("diag");}else{let z=b.rows[ids[i]].get(ids[j]);if(z){if(!sq.has(z.n))sq.set(z.n,rootBound(BigInt(z.n)*BigInt(Q2)**2n).map(Number));let [l,h]=sq.get(z.n);[lo,hi]=z.sign>0?[l,h]:[-h,-l]}}
 let err=Math.max(Math.abs(lo-s),Math.abs(hi-s));if(!Number.isSafeInteger(err)||!Number.isSafeInteger(residual[i]+err)||!Number.isSafeInteger(residual[j]+err))throw Error("residual");residual[i]+=err;if(i!==j)residual[j]+=err;}
 let max=Math.max(...residual);return {nu:b.nu,K:b.K,Lm,del,reverse,n,max,row:residual.indexOf(max),pass:max<guard,physicalLower12:String(BigInt(Lm+eps)*1000000000n-BigInt(max)-4n*1000000000000n)}
}
```
