# AP8 spinless centered oscillator rank transfer and improved exact variational upper
Author frozen standalone replay; independent audit pending. Actual Holstein/chain_8_A_f4_w1_g1.5, source official pinned 8f93cdc52874c5da118c520485f6ce9b5d2eda16 and main SHA050366553bf46df294ff7cc8c4b03c5c10ea1b43 exact. Spinless fixed4, 8-site anti periodic, t=omega=1,g=3/2, unshifted density, no oscillator zero-point. Prior independent exact L−11.9855620344 (active CSV) and U−11.121378795152 from P6-AP8-coherent-profile-heldout independent proof, current upper registry. Published VMC−11.3848±.0008, GFMC−11.388±.016. Preregistered before calculations: material L≥−11.8855620344, stretch L≥−11.42 GFMC2σ lower; separate physical upper gain≥.05. Lower gate currently NOT passed; centered-tail algebra improves but no signed finite PSD established. Variational U gate passed by large margin.

## Centered basis exact algebra
Full physical H=T+sum_i [b_i†b_i−(3/2)n_i(b_i+b_i†)] on 70 electronic masks. Unitary Weyl displacement b_i=a_i+3/4 all 8 modes, so H=T+sum_i a_i†a_i −(3/4)sum_i(2n_i−1)(a_i+a_i†)−9/2 (constant 8*(3/4)^2−2*(3/2)*(3/4)*4 = -9/2). This is a change of orthonormal basis in full oscillator form, not variational approximation or uniform mode double count. Electron number fixed; occupation n_i=0,1. Coupling vector squared norm sum_i(3/4)^2(2n_i−1)^2=8*9/16=9/2 independent of mask. Rank r over all 8 centered modes, normalized rotated creation yields ||B_r||²≤(9/2)(r+1). Uncentered norm²=9(r+1). The uniform mode in this basis decouples exactly and is retained rather than removed. Kinetic min ≥−K, K=4(cos π/8+cos3π/8), K²=16+8sqrt2; rigorous 26/5 < K < 21/4 follows 1.414<sqrt2<1.415 and exact squared rational inequalities. All physical AP electronic hops sign −1 in literal wedge enumeration (wrap phase compensated by even N). Centered couplings signed (occupied−.75, empty+.75). Stoquastic lower argument invalid in centered rank; no assumption of signless matrix.

## Exact centered Rayleigh proof
D8 graph orbit: min over simultaneous spatial permutations of canonical electron mask and oscillator occupations, no assumption physical momentum/eigenstate. All matrix entries covariant including density sign and fermionic AP seam; actual full trial assigns same q to each orbit image, not a quotient basis with missing images. Orbit size = # electron images × # transformed occupation keys in electron stabilizer. Every tuple rank≤M enumerated, exact total full state count 70*C(M+8,8), no physical cutoff premise for upper. Fock coefficients q_{m,n}/sqrt(product n_i!) signed integers; each determinant and centered Fock state orthogonal. Exact row 4Hq=(4r−18)q−4sum_hop q_j−3sum_i(2n_i−1)[n_i^ph q_down+q_up]. Omitting upward outside P only because this is explicit finite support trial; neither boundary shift nor tail correction used for U. Factorial metric integer orbit_size*M! / product n_i!, all exact. Energy Hnum/(4N), upward ceiling at 1e−12. Numerical proposal is not proof; exact contraction accepts only generated q integers. Q arrays frozen by deterministic proposal from given script plus SHA-256 of exact ASCII JSON.stringify(q) (strings, no trailing newline). Combined replay rejects hash/energy mismatch. M8 integer-arithmetic alternative deterministic q separately verified, no dependency on floating eigenstate or optimizer. M10 integer replay in progress and will be appended; floating state hash established below. No SHA secret or private user info.

M8 FLOAT (450 iterations), 56,880 orbits / 900,900 expanded:
{"M":8,"rows":56880,"expanded":900900,"N":"155246016124728273209300704","H":"-7070608102417836226553575616","top":"67575504693141094472288","num":"-7070608102417836226553575616","den":"620984064498913092837202816","upper12":"-11386134534906","q_sha256":"1c908ea16d263c4ed71ac8f445e3d52fceda0dd218fe72f1d8cece21b22268c4","top_weight":0.0004352801211832635}
M10 FLOAT (600 iterations), 192,624 orbits / 3,063,060 expanded:
{"M":10,"rows":192624,"expanded":3063060,"N":"14083574945969538844346094560","H":"-641544097814846926725085150656","top":"657587913103497679627200","num":"-641544097814846926725085150656","den":"56334299783878155377384378240","upper12":"-11388161391480","q_sha256":"08a43dd9b4566bb0c0d709978634c00236295ac56cf9dc1cc0fc3c31b9fa5970","top_weight":0.0000466918317940798}
M8 INTEGER (600 iterations, exact integer updates):
{"M":8,"rows":56880,"expanded":900900,"N":"9896327104437108330764224","H":"-450723647272861701029024896","top":"4308026747673529904064","num":"-450723647272861701029024896","den":"39585308417748433323056896","upper12":"-11386134535477","q_sha256":"6419cf686b9684f598da1b048121be49e080ddcf18200df41a0602ea7e0e3cc5","maxEver":22767209517}

M10 rigorous U−11.388161391480 total improves initial U by .266782596328 and M8 by .002026856574; below VMC center by .003361391480 (~4.20 printed VMC SE), within GFMC1σ. No claim overall nominal GFMC record or exact energy; stochastic variational estimate vs deterministic trial not a discrepancy claim. Prior lower unchanged, true width still .597400642920. The extra integer proposal provides portable generation: max |q|≤2^41, diagonal/offdiag transformed row coefficient absolute sum≤168 → all intermediates <2^50 <2^53; rounding division by 110 with integer guard and binary64 floor exact, since nonintegral fraction at least 1/110 from integer and ULP below this. Starting q exact BigInt rational. No probabilistic data or stochastic score used.

## Exact scalar tail improvement (not AP8 full lower yet)
Rank-adaptive exterior Young completion: for all r≥M+1 choose d_r>0 with r−K−Lrel−d_r−β²_r/d_{r+1}≥0 where relative Lrel=L+9/2, physical constant not included twice. Completion on Q leaves d_{M+1} on first rank; P/Q coupling subtracts β²_M/d_{M+1} only on rankM. This follows by summing 2||B_r||||ψ_r||||ψ_{r+1}||≤β²_r||ψ_r||²/d_{r+1}+d_{r+1}||ψ_{r+1}||²; finite support dense in oscillator number form due bounded electronic T and relative linear phonon perturbation. Thus full infinite H≥L IF signed H_eff≥L (remaining unsolved). Same proof does not establish lower for simply truncated H.

Uncentered failure strengthened: even optimistic kinetic K=26/5 below actual K and old L, exact scalar comparison finite rank11..17 with diag r−K−L and offdiag −sqrt(9(r+1)) has first six leading determinants >0 and D17<0. This principal submatrix exists in exterior for every M≤10, so scalar comparison itself cannot be PSD even with rank-adaptive elimination on its full exterior. Only this overrelaxation fails, not actual full Q or other methods.

Centered tail succeeds at M10 for old, material, stretch and even L=−11.38. Take K=21/4, d_r=r−5 for r≥80; exact affine guard at 80 and decreasing ratio (r+1)/(r−4), then backward d_r directed floor to 1e−12 of r−K−Lrel−β²_r/d_{r+1}. Ceil rational β²/d first and subtract exactly. d11 material 6.038957208592, stretch4.009445228929, L−11.38 3.770184884060. Material M9 d10=3.938782641829 also positive; next d9 negative only this backward rule nonwin. Stretch d10 negative, M9 fails this scalar comparison. Proof full output in replay. Centered signed finite PSD required, not claimed. The lower obstruction eliminated at tail stage, useful transferable result; no phase/gap or ground uniqueness claim.

## Reproducibility
Standalone JS code (Node local or hosted function). The float proposals are deterministic loop order and SHA checked; if platform yields differing last-bit q, run integer proposal and independently recontract, never infer same state. Author proof valid exact Rayleigh whenever q verifies. No GPU or benchmark VM. No public/registry writes.

```javascript
function ap8Build(M,periodic=false){const L=8,Np=4,pc=m=>m.toString(2).split("1").length-1,masks=Array.from({length:256},(_,m)=>m).filter(m=>pc(m)===4),sign=(m,i)=>pc(m&((1<<i)-1))%2?-1:1,B=M+1,pow=Array.from({length:8},(_,i)=>B**i),BigKey=B**8,perm=[];for(let s of [1,-1])for(let a=0;a<8;a++)perm.push(Array.from({length:8},(_,i)=>(a+s*i+8)%8));let transforms=new Map,representatives=[];for(let m of masks){let ms=perm.map(p=>p.reduce((x,j,i)=>x|((m>>i&1)<<j),0)),rep=Math.min(...ms),ps=perm.filter((p,i)=>ms[i]===rep).map(p=>p.map(j=>pow[j]));transforms.set(m,{rep,ps,size:new Set(ms).size});if(m===rep)representatives.push(m)}let hop=new Map;for(let m of masks){let r=[];for(let i=0;i<8;i++){let j=(i+1)%8;for(let[a,b]of [[i,j],[j,i]])if((m>>a&1)&&!(m>>b&1)){let u=m^(1<<a),v=u|(1<<b),t=-(i===7&&!periodic?-1:1)*sign(m,a)*sign(u,b);if(t!==-1)throw Error("CAR seam");r.push(v)}}hop.set(m,r)}
let cid=(m,t)=>{let z=transforms.get(m),min=Infinity;for(let p of z.ps){let k=0;for(let j=0;j<8;j++)k+=p[j]*t[j];if(k<min)min=k}return z.rep*BigKey+min},rows=[],keys=new Map,tuples=[];function enumerate(r,t){if(t.length===7){tuples.push([...t,r]);return}for(let i=0;i<=r;i++)enumerate(r-i,[...t,i])}for(let r=0;r<=M;r++)enumerate(r,[]);for(let t of tuples){let r=t.reduce((a,b)=>a+b,0),k=t.reduce((s,v,i)=>s+v*pow[i],0);for(let m of representatives){let id=m*BigKey+k;if(cid(m,t)!==id)continue;let z=transforms.get(m),stab=new Set(z.ps.map(p=>p.reduce((s,c,i)=>s+c*t[i],0))).size,weight=z.size*stab;keys.set(id,rows.length);rows.push({m,t,r,weight})}}
let total=rows.reduce((s,r)=>s+r.weight,0),expected=70*tuples.length;if(total!==expected)throw Error("orbit cover");let lookup=(m,t)=>{let i=keys.get(cid(m,t));if(i===undefined)throw Error("missing orbit");return i};return{M,rows,total,representatives,masks,hop,lookup}}

function ap8Num(b,steps=300,tau=0){
let {M,rows,hop,lookup}=b,N=rows.length,diag=new Float64Array(N),nb=new Int32Array(N*24).fill(-1),weights=new Float64Array(N*24),x=new Float64Array(N),y=new Float64Array(N),F=[1];for(let i=1;i<=M;i++)F.push(F[i-1]*i);
for(let [i,{m,t,r}]of rows.entries()){
 diag[i]=r-4.5-(r===M?tau:0);let l=0,O=i*24;for(let j of hop.get(m)){nb[O+l]=lookup(j,t);weights[O+l++]=1;}
 let SG=1;for(let h=0;h<8;h++){let sign=m>>h&1?1:-1;if(sign<0&&t[h]%2)SG=-SG;
 if(t[h]){let u=t.slice();u[h]--;nb[O+l]=lookup(m,u);weights[O+l++]=.75*sign*Math.sqrt(t[h])}
 if(r<M){let u=t.slice();u[h]++;nb[O+l]=lookup(m,u);weights[O+l++]=.75*sign*Math.sqrt(t[h]+1)}
 }if(l>24)throw Error("degree");x[i]=SG*.65**r/Math.sqrt(t.reduce((s,v)=>s*F[v],1))*Math.sqrt(hop.get(m).length)
}
let sh=M+8;
for(let k=0;k<steps;k++){let norm=0;for(let i=0;i<N;i++){let z=(sh-diag[i])*x[i],off=i*24;for(let l=0;l<24;l++){let j=nb[off+l];if(j<0)break;z+=weights[off+l]*x[j]}y[i]=z;norm=Math.max(norm,Math.abs(z));}for(let i=0;i<N;i++)y[i]/=norm;[x,y]=[y,x]}
let h=0,nn=0,top=0,min=Infinity,max=-Infinity;for(let i=0;i<N;i++){let v=diag[i]*x[i];for(let l=0;l<24;l++){let j=nb[i*24+l];if(j<0)break;v-=weights[i*24+l]*x[j]}nn+=x[i]*x[i]*rows[i].weight;h+=x[i]*v*rows[i].weight;if(rows[i].r===M)top+=rows[i].weight*x[i]*x[i]}
let q=rows.map(({t},i)=>String(BigInt(Math.round(x[i]*Math.sqrt(t.reduce((s,v)=>s*F[v],1))*1e10))));return {q,e:h/nn,top:top/nn};
}
function ap8Exact(b,Q,tauN=0n,tauD=1n){
let {M,rows,hop,lookup}=b,Qv=Q.map(BigInt),F=[1n],N=0n,H=0n,top=0n,fail=0;if(Q.length!==rows.length)throw Error("q");
for(let i=1;i<=M;i++)F.push(F[i-1]*BigInt(i));
for(let [i,{m,t,r,weight}]of rows.entries()){let q=Qv[i],g=t.reduce((s,v)=>s*F[v],1n);if(F[M]%g!==0n)throw Error("factorial");let w=BigInt(weight)*F[M]/g,v=BigInt(4*r-18)*q;for(let j of hop.get(m))v-=4n*Qv[lookup(j,t)];for(let h=0;h<8;h++){let s=(m>>h&1)?3n:-3n;if(t[h]){let u=t.slice();u[h]--;v-=s*BigInt(t[h])*Qv[lookup(m,u)]}if(r<M){let u=t.slice();u[h]++;v-=s*Qv[lookup(m,u)]}}
N+=w*q*q;H+=w*q*v;if(r===M)top+=w*q*q;}
let n=tauD*H-4n*tauN*top,d=tauD*4n*N,scale=10n**12n;function ceil(a,b){return a<0n?a/b:(a+b-1n)/b}return {M,rows:rows.length,expanded:b.total,N:String(N),H:String(H),top:String(top),num:String(n),den:String(d),upper12:String(ceil(n*scale,d))};
}


function ap8IntegerProposal(b,steps=700){
 const {M,rows,hop,lookup}=b,N=rows.length,pad=24,nb=new Int32Array(N*pad).fill(-1),w=new Int16Array(N*pad),diag=new Int16Array(N);let x=new Float64Array(N),y=new Float64Array(N);
 for(let [i,{m,t,r}] of rows.entries()){let n=0,off=i*pad,sg=1;diag[i]=64-(4*r-18);
 for(let j of hop.get(m)){nb[off+n]=lookup(j,t);w[off+n++]=4}for(let h=0;h<8;h++){let s=(m>>h&1)?1:-1;if(s<0&&t[h]%2)sg=-sg;
 if(t[h]){let u=t.slice();u[h]--;nb[off+n]=lookup(m,u);w[off+n++]=3*s*t[h]}
 if(r<M){let u=t.slice();u[h]++;nb[off+n]=lookup(m,u);w[off+n++]=3*s}}
 if(n>pad)throw Error("degree");let a=10000000000n*13n**BigInt(r)*BigInt(hop.get(m).length),d=8n*20n**BigInt(r);x[i]=sg*Number((a+d/2n)/d);
 }
 let maxEver=0;
 for(let k=0;k<steps;k++){
   let ma=0;for(let i=0;i<N;i++){let v=diag[i]*x[i],off=i*pad;for(let j=0;j<pad;j++){let k0=nb[off+j];if(k0<0)break;v+=w[off+j]*x[k0]}if(!Number.isSafeInteger(v)||Math.abs(v)>2**50)throw Error("exact integer guard");
   let a=Math.abs(v),p=Math.floor((a+55)/110);y[i]=Math.sign(v)*p;ma=Math.max(ma,p);
   }if(ma>2**41)throw Error("bound");maxEver=Math.max(maxEver,ma);[x,y]=[y,x]
 }
 return {q:Array.from(x,String),maxEver,steps};
}

const S=10n**12n;
function exactTail(L,D=4.5,center=true,R=80){
 let beta=BigInt(2*D),l=BigInt(L)+(center?4500000000000n:0n),K=5250000000000n,d=BigInt(R-5)*S,a=[{r:R,d:String(d)}];
 // at r>=R d_r=(r-5), diag residual-rank difference=5-K-L
 let tail=(5n*S-K-l)*2n*BigInt(R-4)-beta*S*BigInt(R+1);if(tail<0n)throw Error("affine tail");
 for(let r=R-1;r>=5;r--){let num=beta*BigInt(r+1)*S*S,den=2n*d;if(den<=0n)break;let z=BigInt(r)*S-K-l-(num+den-1n)/den;
  a.push({r,d:String(z)});if(z<=0n)break;d=z;
 }
 return {L:String(L),center,beta:String(beta)+"/2",R,tailGuard:String(tail),rows:a};
}
function finiteQFail(L,K=5200000000000n,r0=11,R=30){let E=BigInt(L),d0=1n,d1=BigInt(r0)*S-K-E,a=[{r:r0,D:String(d1)}];for(let r=r0+1;r<=R;r++){let z=(BigInt(r)*S-K-E)*d1-9n*BigInt(r)*S*S*d0;a.push({r,D:String(z)});if(z<=0n)break;d0=d1;d1=z;}return {L:String(L),K:String(K),r0,R,rows:a}}

function sha256Ascii(s){
 const K=[0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2];
 const H=[0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19];
 const z=new Uint8Array(Math.ceil((s.length+9)/64)*64);for(let i=0;i<s.length;i++){let c=s.charCodeAt(i);if(c>127)throw Error('ascii');z[i]=c;}z[s.length]=128;
 let bits=BigInt(s.length)*8n;for(let k=0;k<8;k++)z[z.length-k-1]=Number(bits>>BigInt(8*k)&255n);
 let W=new Uint32Array(64),rr=(x,n)=>(x>>>n)|(x<<(32-n));
 for(let p=0;p<z.length;p+=64){
 for(let i=0;i<16;i++)W[i]=(z[p+4*i]<<24)|(z[p+4*i+1]<<16)|(z[p+4*i+2]<<8)|z[p+4*i+3];
 for(let i=16;i<64;i++){let u=W[i-15],v=W[i-2],s0=rr(u,7)^rr(u,18)^(u>>>3),s1=rr(v,17)^rr(v,19)^(v>>>10);W[i]=(W[i-16]+s0+W[i-7]+s1)>>>0;}
 let [a,b,c,d,e,f,g,h]=H;
 for(let i=0;i<64;i++){let S1=rr(e,6)^rr(e,11)^rr(e,25),ch=(e&f)^(~e&g),T1=(h+S1+ch+K[i]+W[i])>>>0,S0=rr(a,2)^rr(a,13)^rr(a,22),maj=(a&b)^(a&c)^(b&c),T2=(S0+maj)>>>0;h=g;g=f;f=e;e=(d+T1)>>>0;d=c;c=b;b=a;a=(T1+T2)>>>0;}
 for(let [i,v] of [a,b,c,d,e,f,g,h].entries())H[i]=(H[i]+v)>>>0;
 }return H.map(x=>x.toString(16).padStart(8,'0')).join('');
}

const t0=finiteQFail(-11985562034400n);if(BigInt(t0.rows.at(-1).D)>=0n||t0.rows.at(-1).r!==17)throw Error("uncentered control");
const tails=[-11985562034400n,-11885562034400n,-11420000000000n,-11380000000000n].map(l=>exactTail(l));console.log(JSON.stringify({uncentered:t0,tails}));
for(const [M,n,expected,hash]of [[8,450,"-11386134534906","1c908ea16d263c4ed71ac8f445e3d52fceda0dd218fe72f1d8cece21b22268c4"],[10,600,"-11388161391480","08a43dd9b4566bb0c0d709978634c00236295ac56cf9dc1cc0fc3c31b9fa5970"]]){let b=ap8Build(M),a=ap8Num(b,n);if(sha256Ascii(JSON.stringify(a.q))!==hash)throw Error("q hash");let e=ap8Exact(b,a.q);if(e.upper12!==expected)throw Error("Rayleigh");console.log(JSON.stringify(e));}
{let b=ap8Build(8),a=ap8IntegerProposal(b,600);if(sha256Ascii(JSON.stringify(a.q))!=="6419cf686b9684f598da1b048121be49e080ddcf18200df41a0602ea7e0e3cc5")throw Error("integer q hash");let e=ap8Exact(b,a.q);if(e.upper12!=="-11386134535477")throw Error("integer Rayleigh");console.log(JSON.stringify(e));}
```

## M10 portable integer proposal PASS (supersedes platform-specific proposal as preferred reproducible witness)
M10 exact deterministic integer power updates, 600 iterations, max absolute coefficient 22813083163; exact receipt {"M":10,"rows":192624,"expanded":3063060,"N":"986039225380062289405360240","H":"-44916695347883793825573159200","top":"46040572271127077700560","num":"-44916695347883793825573159200","den":"3944156901520249157621440960","upper12":"-11388161391493"}. Q hash (SHA256 ASCII JSON.stringify(q), array of decimal strings) f3fb064913fc13dc066dc8b89786b7c147dd8d2c78ed834fcdf75dd158bc4423. The resulting U−11.388161391493 is 13e−12 tighter than frozen floating state; conservative reporting −11.388161391480 remains valid. Same full oscillator trial and no lower finite PSD claim. For independent replay append:
```javascript
{let b=ap8Build(10),a=ap8IntegerProposal(b,600);if(sha256Ascii(JSON.stringify(a.q))!=="f3fb064913fc13dc066dc8b89786b7c147dd8d2c78ed834fcdf75dd158bc4423")throw Error("M10 integer q hash");let e=ap8Exact(b,a.q);if(e.upper12!=="-11388161391493")throw Error("M10 integer Rayleigh");console.log(JSON.stringify(e));}
```

## Exact physical observable transfer using inherited independently audited tangent floors
Previous archived research/certified-Holstein-finite-charge-pattern/rows.json and independent/README.md author4a442212e1cb767525d85108cbae1fbbadd1c08a peer e1aadab541abfbc015a7525cd2e1422ee130e0a2, AP8 actual SHA same. Bound H−8P_A≥−18.103194897058 yields p(two perfect alternating masks)≤(U−floor)/8; conservative new U gives ceil12 .839379188198 vs prior .872727012739. Bound H+4D≥−10.044063029120 gives mean total same-charge defect count ⟨D⟩≥(floor−U)/4=.336024590590 vs prior .269328941508. Consequently occupied NN pair count ⟨D/2⟩≥.168012295295 and uniform bond occupied fraction ≥.021001536911 (outward). Not each bond or thermodynamic CDW. Near D≤2 old floor−19.663594574781 gives cap1.034429147913 >1, still nonwin. Prior exact scalar block formula E≥−9p+L(1−p)−2√(8p(1−p)), L−11.9855620344, squared gate monotonic p≥.5 gives strict p<.859171134474 (last 1e−12 grid step fails). Tangent p cap stronger. These are linear transfers of already audited bounded operators, not new charge optimization.
