# Independent FULL PASS — correlated Li uniform scalar compensation obstruction

Audit of author README blob 820d05664a6aa28ba208453023e79a953d8ceaf6, checker 39c1d38e02528e696c1fe7bf26ec6bac519382bb, exact rows aaa551abddefcc8cb9aeb61c72a1b721a358a64c, numerical screens 613ea0248bb1bd636277b1cf3999a6a1c9a4d252, all directly retrieved from jjoshua2/open-problems connector by exact IDs. Inherited independently audited pair-distance matrix 3394041f4c45023671763e9975b1c3ffc912a9b6 (228 ordered pair support) and prior component solve d1ec0f69af46ea4ca1750520e7d2b664bd07468c re-read. No VM, registry, external issue or PR edits.

## Sources
Fresh official live Atom/Li_q0_s1_none SHA4278cc8deebf82cfbdc8415c3415318c885e08eb, actual Z=3, neutral N_up=2,N_dn=1, all electron basis none. Fresh official Molecule/HLi-R4.151_q0_s0_none SHA906cd54b0b2bd4d18f0bb3c036781ede4e20d474, actual neutral four electrons with N_up=N_dn=2, R=4.151 bohr, all electron, no pseudopotential. Current lower CSV actual Li −7.803; current independently verified 200-shifted ECG LiH upper −7.992682587325 total in upper registry. Explicit neutral Li + H separation at −.5 exact H requires L_Li>−7.492682587325 to certify binding with this U; failure is not proof of nonbinding or exclusion of other channels. All calculations below unit-charge orbitals, scaled by Z=3 for physical pair operators and Z² for physical one-electron Coulomb spectrum. No nominal Monte Carlo value used.

## Independent pair moments and geometry
Use primitive rational/integer radial Laguerre generation r^l L_{n-l-1}^{2l+1}(2r/n)e^{-r/n}, rather than copying radial polynomials. Normalized angular sphere dΩ/(4π); real homogeneous solid harmonics l=0..3 explicitly reconstructed and every polynomial checked harmonic by literal Laplacian, angular mutual orthogonality via normalized sphere monomial moments, all 30 combined one-body orbital orthogonality. Metric and ordered pairs (14² n≤3 support plus core/n4 both orders, total 228) match independent inherited D file and author. All 51,984 D entries symmetric, all 8372 cross-component ordered links exact zero for old 46D component.

Completely different cross integrator: by normalized angular Funk–Hecke kernel, same l harmonics couple with norm factor ⟨Y_i,Y_j⟩/(2l+1), mixed angular harmonics vanish, including different l. For radial pair factor a(r) exp(-r), b(s) exp(-s) and distance d=|r1-r2|, take r=s+x≥s,u=x+2sz, z∈[0,1]. Then cosγ=(r²+s²−u²)/(2rs)=1−2z(x+sz)/(x+s), and u/(2rs)du=u dz/r. Use P_l(1−2v)=Σ_k(-1)^k binom(l,k)binom(l+k,k)v^k. Product radial r²s² and one-body radial monomial r^i s^j gives (x+s)^{i+1-k}s^{j+2}; integer exponent nonnegative since i≥l≥k. Expand (x+2sz)^{p+1}, (x+sz)^k and (x+s)^{i+1−k}, integrate z monomials exactly, then x,s factorial/Laplace integrals in independent triangle; reverse triangle. This treats p=-1 with zero exponent on u, no separate Coulomb multipole routine. Independent all 1368 cross rows p=-1,0,1,2,3,4 match exact author values, p0 core metric, p1 inherited D column match exactly. Author's reported 1140 cross rows omitted redundant control count; independent all six powers checked.

Closed-form full moment independently derived using v=r+s,t=r−s,u=d. Radial+angular distance measure (v²−t²)u/16 dv dt du, t∈[-u,u], 0≤u≤v. Integrate t,u then v with e^{-2v}; m_p=(p+5)!/2^{p+9} [1/(p+3)−1/(3(p+5))], p≥−2. Verified m_-2=1/24,m_-1=5/128,m_0=1/16 and all relevant p through7, matching exact independent cross integrals where p≤4.

## Independent D-projection, SPD
Use exact **fraction-free Bareiss elimination** on integerized closed46D D block with *five* RHS (old G e0 plus b for each p=-1,1,2,3), common denominator and exact Bareiss division checks; all 46 leading pivots positive. Independently backsolve and check **1140 full228 residuals**, including exterior rows. Old w matches all46 stored rational entries. D itself SPD by d>0 almost everywhere and positive diagonal G on independent basis. Define η_p=φ_p−Σ_j x_{jp} e_j; all D-orthogonality rows exact. Independent R_p=4(c_p0−g0 x_{0p}) using full new solve, rather than author old-core dot product. Q_AB=m_{p+q}−Σ c_pi c_qi/G_i exact (I−P) residual Gram because projected subtraction lies P. Also independently compute Q_T by adding rank residual Gram from the 32 n4-containing pair basis states in P\T⊗T (cr_i−G_i x_i) projection. This gives Q_T−Q_AB PSD exactly. 2Q_AB−RR^T, Schur S=m_{p+q+1}−Σ b_pi x_iq and Q_AB all computed. SPD verified **leading principal determinants by direct recursive Laplace expansion** n≤4, pivot as successive determinant ratio, not author Schur update. All exact R,Q_AB,N entries and all four N pivots match author rational arrays exactly, no floating PSD. Independent additional Gram S and Q_AB pivots strict, denominator s=β^TSβ>0 for every nonzero coefficient direction. Q_T and S outward interval entries reproduced numerical-screen exterior and Schur arrays to printed rounding. Receipt below.

## No-go scope
Pair multiplication d positive almost everywhere. From projector in d^{1/2}-weighted form, maximal original pair inverse completion Φ D^{-1} Φ† ≤ d^{-1}; additional rank-one ηη†/s jointly valid if D-orthogonal, without double-spending. φ_p=u^p f and η_p belong L² and form domain of d; near u=0 p=-1 has square-integrable relative measure u² du and weighted d integrability, no assertion kinetic operator H² domain. Core f/√g0=4f with g0=1/16. N=2Q_AB−RR^T≻0 implies for every nonzero combination (real and also complex by Hermitian extension) |⟨core,η⟩|²<2||(I−P)η||²≤2||(I−T⊗T)η||², hence exterior nonzero.

For fixed 0<α<1 and P_Tη nonzero, the rank-two restriction to span(P_Tη,Q_Tη) shows scalar uniform exterior penalty coefficient c must satisfy c≥α/(1−α)||Q_Tη||² if retaining +α|P_Tη><P_Tη| in lower as operator. Indeed top-left=(1−α)||Pη||², offdiag product||Pη||||Qη||, bottom-right=||Qη||²+c, positive determinant iff c≥α/(1−α)||Qη||². If Pη=0, positive part absent and no gain. Same formula sufficient via scalar square completion. Thus author's no-go applies to any uniform scalar exterior penalty retaining this fixed α positive rank-one piece, not all possible operator-valued compensation.

Explicit 1s_up,1s_down,5s_up spin Slater has independent unit-Z hydrogenic eigenvalues −1/2 twice, −1/(2·25), scale Z²=9 -> physical one-body −459/50. Only the unlike-spin core pair remains projected inside P, old core reserve exact frac=(D^{-1} G e0)_0. Two other pairs include 5s, orthogonal to n≤4, thus prior completion vanishes, P_Tη positive part likewise zero, Q_T each has full pair mass one (including same-spin antisymmetric pair). Therefore baseline witness expectation −459/50+3frac in exact outward interval [−7.746093407248,−7.746093407247], too low to yield neutral binding prerequisite. Every new direction with appropriate uniform scalar penalty contributes ≤3/s [α|Rβ|²−2α/(1−α)||Q_Tη||²]<0 for nonzero β (unless α=0, no positive part). If several individually compensated D-orthogonal directions retained, each term separately nonpositive, no double spending. This is an *upper Rayleigh ceiling of the chosen lower-surrogate operator*, so no lower derived from that surrogate can exceed it. NOT physical Li variational energy, lower bound on Li, neutral binding/nonbinding, no-go for every Feshbach/operator-valued compensation or other basis/direction. Formal uncompensated p=-1 saturates core reserve 5/8 and gives −7.305 on n5 witness, but dropping off-sector cross terms without valid compensation violates operator inequality, strictly not a proof. p0 redundant basis control passes. Perturbed author N would fail exact rational equality.

Numeric-only 66 rows (6 directions × 11 α from 0 through .2), common α=0 baseline −7.802848944102928, best p3 α=.002 −7.802721210034063 gain .0001277340688652373, not certified. Numerical scope field correctly says no lower certificate; no promotion or physical energy claim. All prior artifact evidence retained, no publication changes.

## Exact independent receipts
{
  "QT": [
    [
      [
        "15843512237",
        "15843512238"
      ],
      [
        "-15934143524",
        "-15934143523"
      ],
      [
        "-52038670426",
        "-52038670425"
      ],
      [
        "-129694269200",
        "-129694269199"
      ]
    ],
    [
      [
        "-15934143524",
        "-15934143523"
      ],
      [
        "39937671030",
        "39937671031"
      ],
      [
        "171450533549",
        "171450533550"
      ],
      [
        "579639785826",
        "579639785827"
      ]
    ],
    [
      [
        "-52038670426",
        "-52038670425"
      ],
      [
        "171450533549",
        "171450533550"
      ],
      [
        "834107704327",
        "834107704328"
      ],
      [
        "3265735558408",
        "3265735558409"
      ]
    ],
    [
      [
        "-129694269200",
        "-129694269199"
      ],
      [
        "579639785826",
        "579639785827"
      ],
      [
        "3265735558408",
        "3265735558409"
      ],
      [
        "15091610927791",
        "15091610927792"
      ]
    ]
  ],
  "exactResidualRows": 1140,
  "Dcomponent": 46,
  "SPD_N": [
    [
      "30214035874",
      "30214035875"
    ],
    [
      "43510679419",
      "43510679420"
    ],
    [
      "139346529490",
      "139346529491"
    ],
    [
      "799943423348",
      "799943423349"
    ]
  ],
  "SPD_S": [
    [
      "9189445984",
      "9189445985"
    ],
    [
      "47247502136",
      "47247502137"
    ],
    [
      "178243332427",
      "178243332428"
    ],
    [
      "1187313477478",
      "1187313477479"
    ]
  ],
  "SPD_Q": [
    [
      "15782585277",
      "15782585278"
    ],
    [
      "23566094074",
      "23566094075"
    ],
    [
      "69683128473",
      "69683128474"
    ],
    [
      "400165161813",
      "400165161814"
    ]
  ],
  "n5": [
    "-7746093407248",
    "-7746093407247"
  ],
  "ideal": [
    "-7305000000000",
    "-7305000000000"
  ],
  "target": "-299707303493/40000000000",
  "Schur": [
    [
      [
        "9189445984",
        "9189445985"
      ],
      [
        "-23876832561",
        "-23876832560"
      ],
      [
        "-103923667322",
        "-103923667321"
      ],
      [
        "-352916487089",
        "-352916487088"
      ]
    ],
    [
      [
        "-23876832561",
        "-23876832560"
      ],
      [
        "109286403512",
        "109286403513"
      ],
      [
        "585633011652",
        "585633011653"
      ],
      [
        "2480890535207",
        "2480890535208"
      ]
    ],
    [
      [
        "-103923667322",
        "-103923667321"
      ],
      [
        "585633011652",
        "585633011653"
      ],
      [
        "3461762362771",
        "3461762362772"
      ],
      [
        "16368647666845",
        "16368647666846"
      ]
    ],
    [
      [
        "-352916487089",
        "-352916487088"
      ],
      [
        "2480890535207",
        "2480890535208"
      ],
      [
        "16368647666845",
        "16368647666846"
      ],
      [
        "87420207643853",
        "87420207643854"
      ]
    ]
  ],
  "momentChecks": [
    [
      -2,
      "1/24"
    ],
    [
      -1,
      "5/128"
    ],
    [
      0,
      "1/16"
    ],
    [
      1,
      "35/256"
    ],
    [
      2,
      "3/8"
    ],
    [
      3,
      "315/256"
    ],
    [
      4,
      "75/16"
    ],
    [
      5,
      "10395/512"
    ],
    [
      6,
      "1575/16"
    ],
    [
      7,
      "135135/256"
    ]
  ]
}

## Standalone independent checker
Given four inputs fetched by blob: pair.json 3394041..., old.json d1ec0f69..., author.json aaa551..., numeric.json 613ea024... . Reads literal exact strings; implementation below relies on inherited independently audited D, not regenerating its entire 228² integrations anew. Replay in Node or hosted JS with matching inputs.

```javascript
function auditLiCross(){
const Z=0n,O=1n,gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b){[a,b]=[b,a%b]}return a},F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error('zero');let g=gcd(a,b);return[a/g,b/g]},add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),pow=(a,b)=>F(a[0]**BigInt(b),a[1]**BigInt(b)),s=x=>x.join('/'),sum=L=>L.reduce(add,F(0)),fact=n=>{let a=1n;for(let i=2n;i<=BigInt(n);i++)a*=i;return a},choose=(n,k)=>fact(n)/(fact(k)*fact(n-k)),I=(n,b)=>div(F(fact(n)),pow(b,n+1));
function polyRad(n,l){let k=n-l-1,coef=[];for(let j=0;j<=k;j++)coef.push(mul(F((j%2?-1n:1n)*choose(k+2*l+1,k-j),fact(j)),pow(F(2,n),j)));let den=coef.reduce((p,q)=>p*q[1]/gcd(p,q[1]),1n),ints=coef.map(x=>x[0]*den/x[1]),d=ints.reduce(gcd,0n);return Array(l).fill(0n).concat(ints.map(x=>x/d));}
const P=[[[{c:1,k:[0,0,0]}]]],one=i=>{let t=[0,0,0];t[i]=1;return t};
P.push([0,1,2].map(i=>[{c:1,k:one(i)}]));
P.push([[{c:1,k:[1,1,0]}],[{c:1,k:[1,0,1]}],[{c:1,k:[0,1,1]}],[{c:1,k:[2,0,0]},{c:-1,k:[0,2,0]}],[{c:2,k:[0,0,2]},{c:-1,k:[2,0,0]},{c:-1,k:[0,2,0]}]]);
function km(i,j,k){const a=[0,0,0];a[i]++;a[j]++;a[k]++;return a}
P.push([[{c:1,k:[1,1,1]}],...[0,1,2].map(i=>[{c:1,k:km(i,(i+1)%3,(i+1)%3)},{c:-1,k:km(i,(i+2)%3,(i+2)%3)}]),...[0,1,2].map(i=>[{c:2,k:km(i,i,i)},{c:-3,k:km(i,(i+1)%3,(i+1)%3)},{c:-3,k:km(i,(i+2)%3,(i+2)%3)}])]);
const df=n=>{let x=1n;for(let i=n;i>=1;i-=2)x*=BigInt(i);return x};
function sm(k){if(k.some(v=>v%2))return F(0);return F(k.map(x=>df(x-1)).reduce((a,b)=>a*b,1n),df(k.reduce((a,b)=>a+b,0)+1))}
function sp(a,b){return sum(a.flatMap(x=>b.map(y=>mul(F(x.c*y.c),sm(x.k.map((u,i)=>u+y.k[i]))))))}
for(let l=0;l<4;l++)for(let [i,a]of P[l].entries()){let lap=new Map();for(let z of a){if(z.k.reduce((p,q)=>p+q,0)!==l)throw Error("homogeneity");for(let h=0;h<3;h++)if(z.k[h]>=2){let k=z.k.slice();k[h]-=2;let key=k.join();lap.set(key,(lap.get(key)||0)+z.c*z.k[h]*(z.k[h]-1))}}if([...lap.values()].some(x=>x!==0))throw Error("harmonic");for(let m=0;m<=l;m++)for(let [j,b] of P[m].entries())if(m!==l||j!==i){if(sp(a,b)[0])throw Error("ang orthogonal")}}
let orbit=[];for(let n=1;n<=4;n++)for(let l=0;l<n;l++)for(let j=0;j<P[l].length;j++)orbit.push({n,l,j,rad:polyRad(n,l),ang:P[l][j],a:F(1,n)});
function rr(a,b){let f=F(0);for(let i=0;i<a.rad.length;i++)for(let j=0;j<b.rad.length;j++)if(a.rad[i]&&b.rad[j])f=add(f,mul(F(a.rad[i]*b.rad[j]),I(i+j+2,add(a.a,b.a))));return f}
let norm=orbit.map(a=>s(mul(rr(a,a),sp(a.ang,a.ang))));for(let i=0;i<orbit.length;i++)for(let j=0;j<i;j++)if(mul(rr(orbit[i],orbit[j]),sp(orbit[i].ang,orbit[j].ang))[0])throw Error("radial orthogonality");
let pairs=[];for(let i=0;i<14;i++)for(let j=0;j<14;j++)pairs.push([i,j]);for(let n=14;n<30;n++)pairs.push([0,n],[n,0]);
function triangle(a,b,p){
 let l=a.l,h=p+1,AA=add(a.a,F(1)),BB=add(b.a,F(1)),out=F(0),AB=add(AA,BB);
 // u=(r-s)+2sz, r=s+x, cos=1-2z(x+sz)/(x+s)
 for(let i=0;i<a.rad.length;i++)if(a.rad[i])for(let j=0;j<b.rad.length;j++)if(b.rad[j])
 for(let k=0;k<=l;k++){let R=i+1-k;if(R<0)throw Error("r kernel");
 let coeff=F(a.rad[i]*b.rad[j]*(k%2?-1n:1n)*choose(l,k)*choose(l+k,k));
 for(let A=0;A<=h;A++)for(let B=0;B<=k;B++)for(let C=0;C<=R;C++){
 let xp=R-C+h-A+k-B,sp=j+2+A+B+C;
 let co=mul(coeff,F(choose(h,A)*(2n**BigInt(A))*choose(k,B)*choose(R,C),k+A+B+1));
 out=add(out,mul(co,mul(I(xp,AA),I(sp,AB))));
 }}
 return out;
}
const overlaps={};for(let p=-1;p<=4;p++){let cache={};overlaps[p]=pairs.map(([i,j])=>{let a=orbit[i],b=orbit[j],v=sp(a.ang,b.ang);if(!v[0])return '0/1';if(a.l!==b.l)throw Error("angular");let key=[a.n,b.n].sort().join()+"/"+a.l,kernel=cache[key];if(!kernel){kernel=add(triangle(a,b,p),triangle(b,a,p));cache[key]=kernel;}return s(mul(v,kernel));})}
const G=pairs.map(([i,j])=>s(mul(F(...norm[i].split('/')),F(...norm[j].split('/')))));
return {pairs,norm,G,overlaps,radials:orbit.map(a=>a.rad.map(String))}
}
function auditLiCertificate(pair,old,cr,author){
 const gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a},rat=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error("zero");let g=gcd(a,b);return[a/g,b/g]},P=s=>rat(...s.split('/')),F=rat,A=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>rat(a[0]*b[0],a[1]*b[1]),S=(a,b)=>A(a,[-b[0],b[1]]),D=(a,b)=>rat(a[0]*b[1],a[1]*b[0]),sum=v=>v.reduce(A,F(0)),str=x=>x.join('/'),same=(a,b)=>a[0]===b[0]&&a[1]===b[1],fact=n=>{let x=1n;for(let i=2n;i<=BigInt(n);i++)x*=i;return x};
 const ps=[-1,1,2,3],B=[cr.overlaps[0],...ps.map(p=>cr.overlaps[p+1])].map(x=>x.map(P)),C=ps.map(p=>cr.overlaps[p].map(P)),g=cr.G.map(P);
 const err=(cond,m)=>{if(!cond)throw Error(m)};
 err(JSON.stringify(pair.pairs)===JSON.stringify(cr.pairs)&&JSON.stringify(pair.G)===JSON.stringify(cr.G),"pair");
 err(cr.overlaps[1].every((v,i)=>v===pair.D[i][0]),"D column");
 const idx=old[1].idx,idset=new Set(idx),n=idx.length;err(n===46,"component");
 let den=1n,raw=idx.map(i=>[...idx.map(j=>P(pair.D[i][j])),...B.map(b=>b[i])]);
 for(let r of raw)for(let v of r)den=den*v[1]/gcd(den,v[1]);
 let a=raw.map(row=>row.map(v=>v[0]*(den/v[1]))),previous=1n,pivsign=[];
 for(let k=0;k<n-1;k++){let p=a[k][k];err(p>0n,"D pivot");pivsign.push(true);
 for(let i=k+1;i<n;i++)for(let j=k+1;j<n+5;j++){let z=a[i][j]*p-a[i][k]*a[k][j];err(z%previous===0n,"Bareiss divisibility");a[i][j]=z/previous}for(let i=k+1;i<n;i++)a[i][k]=0n;previous=p;
 }
 err(a[n-1][n-1]>0n,"last pivot");pivsign.push(true);
 let X=Array.from({length:5},()=>Array(228).fill(F(0)));
 for(let j=0;j<5;j++)for(let k=n-1;k>=0;k--){let z=F(a[k][n+j]);for(let i=k+1;i<n;i++)z=S(z,M(F(a[k][i]),X[j][idx[i]]));X[j][idx[k]]=D(z,F(a[k][k]));}
 for(let i=0;i<228;i++)for(let q=0;q<5;q++){let z=F(0);for(let j of idx)if(X[q][j][0]&&pair.D[i][j]!=="0/1")z=A(z,M(P(pair.D[i][j]),X[q][j]));err(same(z,B[q][i]),"all component residuals "+q+","+i);}
 for(let i=0;i<n;i++)err(str(X[0][idx[i]])===old[1].q[i],"w exact");
 const moment=p=>M(F(fact(p+5),2n**BigInt(p+9)),S(F(1,p+3),F(1,3*(p+5))));
 for(let p=-1;p<=4;p++)err(str(moment(p))===cr.overlaps[p][0],"moment "+p);err(str(moment(-2))==="1/24","p-2");
 const R=ps.map((p,i)=>M(F(4),S(C[i][0],M(F(1,16),X[i+1][0]))));
 const Q=ps.map((p,i)=>ps.map((q,j)=>S(moment(p+q),sum(g.map((v,k)=>D(M(C[i][k],C[j][k]),v))))));
 const QT=Q.map((row,i)=>row.map((v,j)=>A(v,sum(g.slice(196).map((z,k)=>{let h=k+196;return D(M(S(C[i][h],M(z,X[i+1][h])),S(C[j][h],M(z,X[j+1][h]))),z)})))));const Schur=ps.map((p,i)=>ps.map((q,j)=>S(moment(p+q+1),sum(X[i+1].map((x,k)=>M(x,B[j+1][k]))))));
 const N=Q.map((row,i)=>row.map((v,j)=>S(M(F(2),v),M(R[i],R[j]))));
 // exact determinant via independent Laplace minors n<=4; Schur pivots successive determinant ratios
 function det(m){if(!m.length)return F(1);if(m.length===1)return m[0][0];return sum(m[0].map((x,i)=>M(M(x,F(i%2?-1:1)),det(m.slice(1).map(r=>r.filter((_,j)=>j!==i))))));}
 function piv(m){let p=F(1),out=[];for(let k=1;k<=m.length;k++){let t=det(m.slice(0,k).map(r=>r.slice(0,k)));err(t[0]>0n,"SPD determinant");out.push(D(t,p));p=t;}return out}
 const NP=piv(N),SP=piv(Schur),QP=piv(Q);
 const frac=X[0][0],n5=A(F(-459,50),M(F(3),frac)),target=F(-7492682587325n,10n**12n),ideal=A(F(-459,50),M(F(3),F(5,8)));
 err(frac[0]*P(old[1].diagonal)[1]===P(old[1].diagonal)[0]*frac[1],"old diagonal");
 err(same(Schur[0][0],M(F(1,16),S(F(5,8),frac))),"inverse norm");err(same(D(M(R[0],R[0]),Schur[0][0]),S(F(5,8),frac)),"inverse identity");
 err(S(target,n5)[0]>0n&&S(ideal,target)[0]>0n,"witness threshold");
 const tick=(x)=>{let z=x[0]*10n**12n,t=z/x[1],r=z%x[1];return[String(t-(r<0n?1n:0n)),String(t+(r>0n?1n:0n))]};
 let actual={R:R.map(str),Q:Q.map(r=>r.map(str)),N:N.map(r=>r.map(str)),piv:NP.map(str),pivTick:NP.map(tick),oldCoreReserve:str(frac),n5SurrogateCeilingTick:tick(n5),uncompensatedN5ControlTick:tick(ideal),target:str(target)};
 for(let [k,v] of Object.entries(actual))err(JSON.stringify(v)===JSON.stringify(author[k]),"author exact "+k);
 return {QT:QT.map(row=>row.map(tick)),exactResidualRows:5*228,Dcomponent:n,SPD_N:NP.map(tick),SPD_S:SP.map(tick),SPD_Q:QP.map(tick),n5:tick(n5),ideal:tick(ideal),target:str(target),Schur:Schur.map(r=>r.map(tick)),momentChecks:Array.from({length:10},(_,i)=>[i-2,str(moment(i-2))])};
}
const fs=require("fs"),pair=JSON.parse(fs.readFileSync(process.argv[2],"utf8")),old=JSON.parse(fs.readFileSync(process.argv[3],"utf8")),author=JSON.parse(fs.readFileSync(process.argv[4],"utf8")),num=JSON.parse(fs.readFileSync(process.argv[5],"utf8"));
const cr=auditLiCross();
for(let k of ["pairs","norm","G"])if(JSON.stringify(cr[k])!==JSON.stringify(author.inverseCross[k]))throw Error("cross "+k);
for(let p=-1;p<=4;p++){let a=p===-1?author.inverseCross.chi:author.polynomialCross.overlaps[p];if(JSON.stringify(a)!==JSON.stringify(cr.overlaps[p]))throw Error("power "+p);}
let idx=new Set(old[1].idx),sym=0,closed=0;for(let i=0;i<228;i++)for(let j=0;j<228;j++){if(pair.D[i][j]!==pair.D[j][i])throw Error("D symmetry");sym++;if(idx.has(i)&&!idx.has(j)){if(pair.D[i][j]!=="0/1")throw Error("closed");closed++;}}
let result=auditLiCertificate(pair,old,cr,author.results);
const best=num.screenRows.reduce((a,b)=>a.e>b.e?a:b);if(num.screenRows.length!==66||best.name!=="p3"||best.alpha!==.002||!num.scope.includes("not lower certificate"))throw Error("numeric label");
for(let [K,A]of [["Schur",num.polynomialSchurNumeric],["QT",num.exteriorNumeric]])for(let i=0;i<4;i++)for(let j=0;j<4;j++){let [lo,hi]=result[K][i][j].map(x=>Number(x)/1e12);if(A[i][j]<lo-1e-10||A[i][j]>hi+1e-10)throw Error("numeric sanity");}
console.log(JSON.stringify({scope:"independent exact family no-go, numerical screens not promoted",crossRows:1368,sym,closed,result,bestNumeric:best},null,2));
```
