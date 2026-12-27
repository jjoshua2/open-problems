# Independent PASS — fixed-space neutral Li distance-completion ceiling
Dec 27 2026, hosted exact arithmetic, separate reviewer. Author README blob 4e5f6d0c38f5ed320525e7bf2b31d0bb98675288, ceiling.js 95baf8eec437d523d909093847dfd698d0ce195e, rows.json d1ec0f69af46ea4ca1750520e7d2b664bd07468c, inherited n4-pair.json 3394041f4c45023671763e9975b1c3ffc912a9b6 fetched directly from jjoshua2/open-problems. Independent original integral proof read at research/certified-atomic-li-n4-cross-reserve/independent/INDEPENDENT_AUDIT.md blob b42314702ef4f27c988cf9b1e1d5de941964e644; original independent proof regenerated 51,984 distance entries, full n<=3 rank14 and n4 rank16, complete angular/radial ODE and positive orthogonal metric, true untruncated sector lower −7.803. That exact D compression is inherited, not re-integrated in this ceiling audit. The associated current active lower register explicitly identifies the exact independent PASS.

New fresh official source immutable pin 8f93cdc52874c5da118c520485f6ce9b5d2eda16 and live default in official quantum-many-body-leaderboard/quantum-many-body-leaderboard:
- data/Atom/Li_q0_s1_none.json both bytes 4278cc8deebf82cfbdc8415c3415318c885e08eb, Z3 neutral, fixed 2 up 1 down, 3 electrons, basis none.
- data/Molecule/HLi-R4.151_q0_s0_none.json both bytes 906cd54b0b2bd4d18f0bb3c036781ede4e20d474, neutral fixed2up2down, H(0,0,0),Li(0,0,4.151) bohr, no orbital basis.
- Prior LiH independent full proof (200 ECG) research/certified-LiH-R4.151-200-shifted-ECG-scale-ladder/independent/README.md blob 8863aa4e08e5174df2099049ecee183a50334882 confirms conservative U_total=−7.992682587325 Ha and exact H separated −.5, thus required Li lower >−7.492682587325. Current L−7.803 leaves .310317412675. Both staged-material gates of molecular trial failed; no new molecular or atomic energy asserted here.

## Mathematical review
Let P projection onto selected finite ordered pair space of unit-charge orthogonally hydrogenic orbitals A=T⊗T (n<=3 complete) rank196, enlarged B=(1s⊗n4)⊕(n4⊗1s) adds32. Finite basis not assumed normalized; inherited diagonal Gram G. Distance multiplication d=|r1−r2| finite forms on test space, d>0 a.e., its compression SPD as inherited independent proof. For all admissible ψ and φ in fixed pair support, identity of nonnegative form ||d^(−1/2)ψ−d^(1/2)φ||² gives ⟨ψ,d^-1ψ⟩ ≥ 2 Re⟨ψ,φ⟩−⟨φ,dφ⟩. Maximizing RHS over all test choices φ in P yields positive form S_P=P(PdP|RanP)^−1P. Any particular symmetric/nonsymmetric linear test, nonlinear test choice, rounded, compensated Dhat≥D, or lower evaluation thereof cannot exceed S_P; convex splitting of a pair with nonnegative weights summing≤1 likewise cannot exceed S_P. This is a ceiling on the surrogate pair operator, NOT an upper of true Coulomb multiplication. The family restriction is joint support only, no separate positive off-support exterior repulsion terms or independent positive operators even when a different proof of them exists. No unrestricted no-go against better decompositions or larger supports.

The actual Pauli-admissible test is determinant of 1s↑,1s↓, and spatial n=5↑ with principal n5 distinct from n<=4. In fixed-species coordinate product, antisymmetrize the two up electrons. Nuclear one-body operator exact on both core and n5: −Z²/2 each core, −Z²/(2·5²) third, total −9−9/50 (since Z=3); orthogonality by different hydrogenic eigenvalues. By direct minus exchange for same species, 1s↑–n5↑ pair projects to zero in both ordered orientations of P. Opposite-spin pair involving n5 also projects zero. Only one opposite-spin core pair remains, exactly normalized 1s⊗1s (not twice). Arbitrary spectator correlations/test choices within fixed support cannot beat per-pair maximum even if test depends on spectator state, by tensor positivity. At unit-charge unnormalized pair basis, normalized core u=φ_0/sqrt(G_00); maximizer coordinates x/sqrt(G_00) where D x=G e0. Outcome ⟨u,S_P u⟩=x0 (normalization cancels), G_00=1/16. Dilation by Z yields core expectation 3x0. Variational upper of the maximal LOWER surrogate at the test determinant =−459/50+3x0; any method-family surrogate ground inf ≤ this trial, including actual valid lower one-body terms no larger than h on the trial. A diffuse n→∞ determinant family yields limit −9+3x0 below target as separate core-reserve diagnostic; this is NOT authorization to replace actual n5 one-body lower by zero. No physical Li energy upper or LiH binding claim.

## Independent exact replay
Parsed entire 228×228 D matrix and G exact BigInt, all 51,984 symmetry checks, metric positivity, complete unique 196/32 pair index cover. Checked full pair-swap metric and all 51,984 distance swap identities, independent of author's selected-component symmetry test. Found 8 disconnected matrix components for each cap, fraction-free Bareiss after clearing per-component integer LCM denominators (not original rational elimination); every leading principal determinant positive, all196+228 states verified algebraically, no physical SPD inference based on numerical eigensolve. Seed components sizes40/46; author q solution and all seed pivots exactly matched, full source rows 196+228 independently reproduce D q=G e0. Exact rational comparison reconstructs 8 named numeric fields per case including required reserves and shortfalls (all matches). Raw receipts:
[
  {
    "cap": 196,
    "nComps": 8,
    "sizes": [
      40,
      28,
      28,
      28,
      20,
      20,
      20,
      12
    ],
    "nPSD": 196,
    "seedComponent": 40,
    "residualRows": 196,
    "qAndPivMatch": 40,
    "allNumericMatches": 8,
    "diagFloor12": "476584012286",
    "n5Floor12": "-7750247963140",
    "diffuseFloor12": "-7570247963140",
    "limitShortfallFloor12": "25855125271",
    "n5ShortfallFloor12": "85855125271",
    "LCMDigits": 52
  },
  {
    "cap": 228,
    "nComps": 8,
    "sizes": [
      46,
      34,
      34,
      34,
      22,
      22,
      22,
      14
    ],
    "nPSD": 228,
    "seedComponent": 46,
    "residualRows": 228,
    "qAndPivMatch": 46,
    "allNumericMatches": 8,
    "diagFloor12": "477968864250",
    "n5Floor12": "-7746093407248",
    "diffuseFloor12": "-7566093407248",
    "limitShortfallFloor12": "24470273307",
    "n5ShortfallFloor12": "84470273307",
    "LCMDigits": 86
  }
]
In n3 full pair family x0 in [.476584012286,.476584012287], n5 trial [−7.750247963140,−7.750247963139], diffuse [−7.570247963140,−7.570247963139]. Enlarged n4 family x0 [.477968864250,.477968864251], n5 [−7.746093407248,−7.746093407247], diffuse [−7.566093407248,−7.566093407247]. All strict below neutral threshold −7.492682587325. Required hypothetical zero exterior reserve >.502439137558..., gap ≥.024470273307; actual n5 required >.562439137558..., gap ≥.084470273307. All exact comparisons use rational cross products and directed floors; no error-bar fit. Therefore full fixed-space method-family nonwin **PASS**, stronger than earlier frozen compensation witness only. No active energy endpoint, no claim larger supports/exterior terms cannot help. No registry/public edits.

## New diagnostic alternative, not a certificate
Exact normalized unit-charge core product Coulomb expectation 5/8: normalized radial density 4r²e^(−2r), angular mean inverse distance =1/max(r,s). Split at r=s, interchange integration, obtaining 32∫r²e^(−4r)(r/2+1/4)dr =32(3/256+2/256)=5/8. On unit 3D relative coordinate, v=d^-1u∈L² (d^-2 volume near coincidence integrable, exponential tails), d^(1/2)v∈L² by finite Coulomb form. Enlarging the **test support** by this one correlated direction v makes the completion optimum on u exactly attain 5/8, since it contains the unrestricted maximizing φ=d^-1u. This is exact for core trial only. Its Z=3 core contribution 15/8, hence n5 determinant expectation for the enlarged *maximal* surrogate at least −459/50+15/8=−7.305 (other pair terms positive), above −7.492682587325 by .187682587325: earlier witness no longer rejects. A different determinant might still produce a nonwin. New v contains off-shell/exterior modes and generally couples count sectors; proof of a stronger full Li L would need new joint surrogate and rigorous all-sector/exterior comparison, not inserting 5/8 core projector by fiat. This suggests adding a correlation-adapted test direction rather than repeatedly optimizing weights on unchanged pair support. No literature novelty claim.

## Independent replay code
Hosted functions.exec can fetch the two inputs by exact blobs, set a=JSON.parse(matrix), rows=JSON.parse(author output), run the following. The array `out` returns the receipt above.

```js
const abs=x=>x<0n?-x:x,gcd=(x,y)=>{x=abs(x);y=abs(y);while(y){[x,y]=[y,x%y]}return x},lcm=(x,y)=>x/gcd(x,y)*y;
const Q=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero");if(d<0n){n=-n;d=-d}let g=gcd(n,d);return[n/g,d/g]},P=x=>Q(...x.split("/")), F=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),M=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),D=(x,y)=>Q(x[0]*y[1],x[1]*y[0]),N=x=>[-x[0],x[1]],S=(x,y)=>F(x,N(y)),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1],z=Q(0),cmp=(x,y)=>x[0]*y[1]-y[0]*x[1];
if(a.n!==30||a.pairs.length!==228||a.G.length!==228||a.D.length!==228||a.D.some(r=>r.length!==228))throw Error("shape");
const G=a.G.map(P),A=a.D.map(r=>r.map(P));
if(!eq(G[0],Q(1,16)))throw Error("G00");
for(let i=0;i<228;i++){if(G[i][0]<=0n||A[i][i][0]<=0n)throw Error("positive metric");for(let j=0;j<228;j++)if(!eq(A[i][j],A[j][i]))throw Error("symmetry");}
let allPairs=new Set(a.pairs.map(x=>x.join(",")));if(allPairs.size!==228||a.pairs.some((p,i)=>i<196&&(p[0]!==Math.floor(i/14)||p[1]!==i%14)))throw Error("pair A");for(let j=14;j<30;j++)if(!allPairs.has("0,"+j)||!allPairs.has(j+",0"))throw Error("B shell");
for(let i=0;i<228;i++){let [m,n]=a.pairs[i],j=a.pairs.findIndex(p=>p[0]===n&&p[1]===m);if(j<0||!eq(G[i],G[j]))throw Error("swap metric");for(let k=0;k<228;k++){let [p,q]=a.pairs[k],l=a.pairs.findIndex(s=>s[0]===q&&s[1]===p);if(!eq(A[i][k],A[j][l]))throw Error("swap D");}}
function components(cap){let rem=new Set(Array.from({length:cap},(_,i)=>i)),comps=[];while(rem.size){let x=rem.values().next().value,cc=[x];rem.delete(x);for(let k=0;k<cc.length;k++)for(let j=0;j<cap;j++)if(rem.has(j)&&A[cc[k]][j][0]!==0n){cc.push(j);rem.delete(j)}cc.sort((a,b)=>a-b);comps.push(cc)}return comps}
function bareiss(cc,solve){let n=cc.length,L=1n;for(let i of cc)for(let j of cc)L=lcm(L,A[i][j][1]);if(solve)L=lcm(L,G[0][1]);let mat=cc.map(i=>cc.map(j=>A[i][j][0]*(L/A[i][j][1])).concat(solve?[i===0?G[0][0]*(L/G[0][1]):0n]:[])),piv=[],prev=1n;
for(let k=0;k<n;k++){let d=mat[k][k];if(d<=0n)throw Error("Bareiss nonpositive");piv.push(Q(d,prev*L));for(let i=k+1;i<n;i++){for(let j=k+1;j<mat[i].length;j++){let t=d*mat[i][j]-mat[i][k]*mat[k][j];if(t%prev)throw Error("not exact Bareiss");mat[i][j]=t/prev}mat[i][k]=0n;}prev=d}
if(!solve)return {n,piv};let q=Array(n).fill(z);for(let i=n-1;i>=0;i--){let v=Q(mat[i][n]);for(let j=i+1;j<n;j++)v=S(v,M(Q(mat[i][j]),q[j]));q[i]=D(v,Q(mat[i][i]))}return {n,L:L.toString(),q,piv}}
const out=[];for(let row of rows){const cap=row.cap,comps=components(cap),c0=comps.find(x=>x.includes(0));let s=bareiss(c0,true);for(let i=0;i<cap;i++){let v=z;for(let j=0;j<c0.length;j++)v=F(v,M(A[i][c0[j]],s.q[j]));if(!eq(v,i===0?G[0]:z))throw Error("residual mismatch")}
if(JSON.stringify(c0)!==JSON.stringify(row.idx)||s.q.some((v,i)=>!eq(v,P(row.q[i])))||s.piv.some((v,i)=>!eq(v,P(row.piv[i]))))throw Error("author mismatch");
let nPSD=s.n;for(let cc of comps)if(cc!==c0)nPSD+=bareiss(cc,false).n;
let x=s.q[0],n5=F(Q(-459,50),M(Q(3),x)),diff=F(Q(-9),M(Q(3),x)),target=Q(-7492682587325n,10n**12n),need=D(F(target,Q(9)),Q(3)),need5=D(F(target,Q(459,50)),Q(3)),short=S(need,x),short5=S(need5,x);
for(let [key,val] of Object.entries({diagonal:x,n5OrExteriorBoundary:n5,diffuseLimit:diff,target,requiredLimitReserve:need,requiredN5Reserve:need5,limitShortfall:short,actualShortfall:short5}))if(!eq(val,P(row[key])))throw Error("author numeric "+key);
if(cmp(n5,target)>=0n||cmp(diff,target)>=0n||cmp(short,z)<=0n||cmp(short5,z)<=0n)throw Error("nonwin");
const floor12=x=>{let n=x[0]*10n**12n,r=n/x[1];if(n<0n&&n%x[1])r--;return r.toString()};
out.push({cap,nComps:comps.length,sizes:comps.map(x=>x.length).sort((a,b)=>b-a),nPSD,seedComponent:s.n,residualRows:cap,qAndPivMatch:s.n,allNumericMatches:8,diagFloor12:floor12(x),n5Floor12:floor12(n5),diffuseFloor12:floor12(diff),limitShortfallFloor12:floor12(short),n5ShortfallFloor12:floor12(short5),LCMDigits:s.L.length});}
console.log(JSON.stringify(out,null,2));
```
