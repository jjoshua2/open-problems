# P30 g=1.28452325787 full oscillator exact selected-state residual and finite gap research
Author independently checkable packet, audit pending. Actual Holstein/chain_30_P_f1_w0.5_g1.28452, official pinned 8f93cdc52874c5da118c520485f6ce9b5d2eda16 and live byte SHA7d95514dfc51341a65eaeafd14f1514bd7219156, one spinless electron, periodic30, t=1, omega=.5, literal g=1.28452325787, total/e no oscillator zero-point. Listed best VMC−3.65348221 and ED−3.6542586052738435 both nominal no sigma. Prior active lower−3.6542661498 HOL-C labeled double precision allowance, no dedicated exact U. The g1.14891252931 adjacent case had unregistered exact diagnostic and was not duplicated. Preregistered exact full oscillator interval width<=.001 and separate material U better than best VMC by >=.0001. U gate PASS; through Ad3 precision gate FAIL and old numerically stronger allowance untouched. No new numerical ED record.

## Mathematical full oscillator and exact pole
Physical one-electron relative occupation Bloch sectors H_k=omega Nph−g(b0+b0†)−e^{ik}S−e^{-ik}S†, cyclic shift of all 30 oscillator labels. Modulus of coefficients removes phases and source signs, lowering form to k0 (phonon parity sign gauge); vacuum itself fixed by shift. Bounded shifts and infinitesimally number-form-bounded linear source imply H≥c Nph−constant, finite-number sector multiplicities finite, compact resolvent. Finite oscillator support dense form core. No physical oscillator truncation on lower. Prior certified P30 adjacent coupling CF-Temple proof (research/certified-Holstein-P30-adjacent-coupling-CF-Temple/INDEPENDENT_AUDIT.md) transfers exact norm-lumping: partition 30 modes into classes modulo5, norm each fiber of fixed 5 summed occupations. Number preserved; shifts send disjoint fibers bijectively, source origin creation norm≤sqrt(C0+1); triangle Cauchy bounds physical form below by 5-mode auxiliary form on nonnegative lumped norm vector, no linear space equivalence. Vacuum maps uniquely to coarse vacuum, so vacuum-excluded actual k0 Q≥ auxiliary Q5. For Q5 retain rank1..18; tail rank≥19, drop only bounded hopping to−2. Fixed four off-origin occupations split comparison into independent origin chains. For rest r>18, completion square ≥.5r−2−2g² >ell; for r≤18 first tail coordinate n0=19−r. Tail central n>=65 lower bound .5s−2−2g√s+.5r≥9+.5r via exact squared and monotonic guards. Directed backward reciprocal ceil with fixed 10^12 scaling, a65=9+.5r−ell, a_n=.5(n+r)−2−ell−g²(n+1)/a_{n+1}, all positive; exact boundary compressed inverse at first central coordinate ≤1/a_{19-r}. True Q tail inverse ≤ comparison inverse. P/Q linked only by origin raise, one distinct tail image per retained boundary configuration, correction g²(n0+1)/a at boundary. All 33648 retained q positive, row formula h=D n q−2D(q_left+q_right)−2G(q_up+n0 q_down), no vacuum. Exact (h−2ell_scaled q)*a−2G²(n0+1)q on boundary, others multiply D. All nonnegative implies symmetric Z-matrix PSD via congruence positive vector q/sqrt(prod n_i!), yields true full Q30 k0 ≥ell. Thus by codim-one minmax second k0 eigenvalue≥ell. Author numerical Lanczos plus positive power polish serves only candidate q.

Exact pole ell−3.637 PASS: {"M":18,"ell":"-3637000000000","dim":33648,"boundary":7315,"bad":0,"min":"2604663603840209781250104900976640000000000000","pmin":"6559143963638"}, frozen q SHA256 of ASCII JSON.stringify decimal-string array 54769ab63e4ace1ab59118b7ff4f664a183cd387d36b446d840f21d25150ccb5. Alternative ell−3.64 also PASS; stronger ell−3.62 and−3.58 exact row failures for proposed q, not universal impossibility. 6-residue M16 screen ell−3.61 has numerical effective min−3.63559556 and all 74612 author rows fail; negligible benefit over Q5, no certified Q6 pole claim.

## Physical reflection-orbit selected support with full leakage
Actual k0 relative occupation basis packed base32 (five bits/mode, all ranks<31). Reflection j→−j (origin fixed) maps shift left↔right and preserves origin creation; Hamiltonian invariant. Canonical x=min(x,reflect(x)); pair images y=max; each weight 1 if fixed, otherwise2. Enumerate BFS Gen17 under shifts, origin creation/annihilation, quotient only by reflection; actual explicit full-space trial repeated same coefficient on every orbit image. Expanded Gen17=361639 and exterior369369 independently known from prior P30 same geometry, matches. New adaptive increments select whole reflection orbits based on omitted squared residual (approximate ranking only), preserve all previous support. Candidate q from Lanczos in orbit-weight metric; deterministic loop order and exact hash, numerical tridiagonal solve not evidence. Quantize physical coefficients multiplied by sqrt(prod n!) to signed decimal integers q. Exact physical Fock q/sqrt(prod n!), signed q permitted, no positive-row lower from physical selected support. All retained and EVERY one-step exterior orbit reconstructed by literal generating operations; evaluate exact h=2D Hq with reflection weights and factorial metric F(maxRank+1)/prod n_i!. Z=norm integer, H=inner moment h, R=full h² sum incl outside, E=H/(2D Z), variance=[R Z-H²]/[(2D Z)²]. Full finite Fock support in domain H and H² expectation; exact residual includes all exterior low-rank distant configurations. Rayleigh U rounded up, Temple lower (pole B H−D R)/(B(pole B Z−D H)), B=2D, scaled pole and mean below pole verified. All arithmetic exact directed 1e−12. No restricted eigenminimum or global lower from truncated matrix alone.

Frozen Gen17 (Lanczos110) physical exact diagnostic:
{"gen":17,"rows":180921,"expanded":"361639","exterior":184719,"expandedLeak":"369369","zero":0,"Z":"4646184388825204031827242380189551554797986881207848560706304","H":"-33954861769691926904394079223497882222136672136608439046045639487050321920","R":"248167466006629808230667243930359221283811198235866143963727529802323522334979797708800","leak":"21344089499558973957261823969753276922974211652815041909307208756017575279348224000","variance24":"1148474087193721172246","L":"-3735749632125","U":"-3654058785458","width12":"81690846667","pole":"-3640000000000","Tn":"-976072323272580366678347183294638706656225081356707708515274336597178757379797708800000000000000","Td":"261278838088883105383509391435893806414655282830603048207492734100643840000000000000000000000000"}
q SHA256 c4a70eb4d8913ea161310272c1a2c370baf6473bf2f71181e1266e1e66cb34f6.
Ad1 +40000 highest omitted squared-residual orbits, Lanczos75:
{"gen":17,"maxRank":18,"rows":220921,"expanded":"441590","exterior":221032,"expandedLeak":"441985","zero":0,"Z":"88345776121730256697713711003441749727278672570940522720109056","H":"-645664073326465240857374836437674713750406591177439334097592160705223270400","R":"4718913371862756656850832127551912922289843479531923257091561927810276426506016006963200","leak":"158113998387516181775780356319213835432113609485223269855178902665575635466380185600","variance24":"447429422572657542565","L":"-3680219723056","U":"-3654187566572","width12":"26032156484","pole":"-3637000000000","Tn":"-22352902486048494854287567304267054469385935307229540865676550840482357616416006963200000000000000","Td":"6073795633998707276410605197278852468363053792835943663037774722446540800000000000000000000000000"}
q SHA 5cba64ab3c7cb0b473002c82357aa479354fc09702aa9e23befcb3e932cb4081, selected list SHA c053051ea21578e634706837e3c1ca3e0792a4b8da1b591fa5c17399a7428fa9, prior residual coverage 0.9999999999801819.
Ad2 +70000, Lanczos75:
{"gen":17,"maxRank":19,"rows":290921,"expanded":"581529","exterior":285176,"expandedLeak":"570260","zero":0,"Z":"1767450128171273688815366714016836321728160104945427126658634240","H":"-12917355876318284480507137342546817348154651689432900967979612226208468684800","R":"94407260804206482057520254317411928551769066524037716222613770896758568852178178872320000","leak":"1155547874613840192811311880614589238540641858424204985080630655486417115747267584000","variance24":"163448441372635794518","L":"-3663718472455","U":"-3654234897615","width12":"9483574840","pole":"-3637000000000","Tn":"-446414159867280746311337287726379161292130135102794581530071563318167638942978872320000000000000000","Td":"121847288000879336128319729576699887808030172119728097329413528896937369600000000000000000000000000"}
q SHA 46ad208c74bf547995667c997b25fb65c114e7856e0a04c3f3ebee9a209d0948, selection SHA e817733589cac2f753e767f84e63e1b6756a1076b9a71e93fbfff546c048ef18, coverage 0.9999999999790099.
Ad3 +100000, Lanczos75:
{"gen":17,"maxRank":20,"rows":390921,"expanded":"781459","exterior":377429,"expandedLeak":"754753","zero":0,"Z":"37120547647072301215107799753254321893897274692666066321300259840","H":"-271295616780601948942971849980746347896717052493886691051103693070144808422400","R":"1982773058003308815737901067865260500994570410140994805728452029011063544603052190168576000","leak":"8353556062666236522639982419054725367338388463936574264603693738178019349863835136000","variance24":"56259649925484610662","L":"-3657512459055","U":"-3654251270212","width12":"3261188843","pole":"-3637000000000","Tn":"-9368741541210239126723831105311566393850570300463015022723765618830208138514590168576000000000000000","Td":"2561506391596059808555429151148820881016552758867449259931205987969616844800000000000000000000000000"}
q SHA 546f7497bd2b4e4437b308aba1be0a7800c9297d6f6388c41d9d3682631a206a, selection SHA 60fd45176dedf34f84bc027dddf9cb5bb97a8be955b2ac81a3fdd0ab2a7bf0ff, coverage 0.9999999999760799.
Ad4 +140000 ongoing. If further precision gate misses, preserve exact U and exact but numerically weaker Temple floor separately, no replacement of prior active allowance lower. Ad3 U−3.654251270212 only 7.335µ above stronger listed ED, variance .0000562596499255, Temple width .003261188843 (vs Gen17 width .081690846667, which used slightly weaker pole−3.64). No MC uncertainty comparison since none printed.

## New finite physical conclusion independent of precision gate
Use actual k0 vacuum-excluded Q lower ell and physical U. E0≤U<ell and compactness imply exactly one k0 eigenvalue below ell (codim-one minmax) and unique k0 ground. Its normalized bare vacuum probability p satisfies ||Qψ||≤g/(ell−E0)||Pψ|| by eigenrow (QHQ−E0)^−1 norm bound and exact rank-one coupling QHP with norm g. Thus p≥Δ²/(g²+Δ²), Δ=ell−U>0. For k≠0, modulus comparison retains vacuum self-loop phase cost c_k=2(1−cos k)≥2(1−cos π/15)>.043 by π∈(3.141,3.15), cos Taylor bound 1−cos x≥x²/2−x⁴/24 (x∈[.2094,.21]), exact rational .2094²−.21^4/12 > .043. H_k form on modulus vector ≥ H0 + c Pvac. In k0, H0−E0≥Δ(I−|ψ0><ψ0|). Min eigenvalue of ΔQ_g+cPvac lower ≥Δ c p/(Δ+c): rank-two span trace Δ+c and determinant Δ c p (other directions Δ). So actual global ground unique k0, all other momenta positive gap (tiny but strict, no actual first sector/multiplicity/dispersion claim), k0 higher gap≥Δ. Using Ad2 Δ=.017234897615, exact p≥.000179992866 and all-momentum gap≥.000002214543 t, may update with final stronger U. No TDL or phase.

## Standalone hosted/Node replay
SHA hashes of exact generated q and selection arrays (ASCII JSON.stringify decimal strings), compare identity. Float proposals deterministic loop order, if a platform differs recheck exact arithmetic on its actual candidates rather than claiming same state. No benchmark VM/GPU or registry/public writes.

```javascript

const D=10n**12n,G=1284523257870n,GG=Number(G)/1e12;
function ceilp(a,b){if(a<0n||b<=0n)throw Error("ceil");return (a+b-1n)/b}
function cfPen(M,ell,g=G){let n65=65n,tail=9n*D,x=(n65-4n)*D-2n*tail;
 if(x<0n||x*x<16n*g*g*n65||n65*D*D<4n*g*g||(BigInt(M+1)*D/2n-2n*D-ell)*D<=2n*g*g)throw Error("tail");
 let pen=[],pmin=null;for(let r=0;r<=M;r++){let p=9n*D+BigInt(r)*D/2n-ell;for(let n=64;n>=M+1-r;n--){p=BigInt(n+r)*D/2n-2n*D-ell-ceilp(g*g*BigInt(n+1),p);if(p<=0n)throw Error("pivot");if(pmin===null||p<pmin)pmin=p;}pen.push(p)}
 return{pen,pmin};
}
function q5Graph(M,ell,g=G){const b=M+2,last=b**4,rows=[],idx=new Map(),pen=cfPen(M,ell,g).pen;
 for(let a=0;a<=M;a++)for(let c=0;c<=M-a;c++)for(let d=0;d<=M-a-c;d++)for(let e=0;e<=M-a-c-d;e++)for(let f=0;f<=M-a-c-d-e;f++){let n=a+c+d+e+f;if(n){let x=a+b*c+b*b*d+b**3*e+last*f;idx.set(x,rows.length);rows.push({x,n,n0:a,fac:[a,c,d,e,f]});}}
 let N=rows.length,ind=new Int32Array(N*4).fill(-1),w=new Float64Array(N*4),dia=new Float64Array(N),wt=new Uint8Array(N).fill(1);
 for(let [i,{x,n,n0}]of rows.entries()){let j=i*4,lr=Math.floor(x/b)+n0*last,rr=x*b%(b*last)+Math.floor(x/last);
 dia[i]=n*.5-(n===M?Number(g*g*BigInt(n0+1))/Number(pen[n-n0])/1e12:0);
 ind[j]=idx.get(lr);ind[j+1]=idx.get(rr);w[j]=w[j+1]=-1;
 if(n<M){ind[j+2]=idx.get(x+1);w[j+2]=-Number(g)/1e12*Math.sqrt(n0+1)}
 if(n0&&n>1){ind[j+3]=idx.get(x-1);w[j+3]=-Number(g)/1e12*Math.sqrt(n0)}
 }
 return {M,ell,g,pen,rows,idx,b,last,N,ind,w,dia,wt};
}
function dot(a,b,wt){let s=0;for(let i=0;i<a.length;i++)s+=a[i]*b[i]*wt[i];return s}
function mv(g,x,y){for(let i=0;i<g.N;i++){let z=g.dia[i]*x[i],k=i*4;for(let l=0;l<4;l++){let j=g.ind[k+l];if(j>=0)z+=g.w[k+l]*x[j]}y[i]=z}}
function normalize(x,w){let z=Math.sqrt(dot(x,x,w));for(let i=0;i<x.length;i++)x[i]/=z;return z}
function sturm(a,b,x){let p=a[0]-x,k=p<0?1:0;if(Math.abs(p)<1e-20)p=-1e-20;for(let i=1;i<a.length;i++){p=a[i]-x-b[i-1]*b[i-1]/p;if(p<0)k++;if(Math.abs(p)<1e-20)p=-1e-20;}return k}
function tridiagGround(a,b){let lo=Math.min(...a)-2*Math.max(...b)-1,hi=Math.min(...a);for(let i=0;i<80;i++){let m=(lo+hi)/2;if(sturm(a,b,m)>0)hi=m;else lo=m;}let E=(lo+hi)/2,shift=lo-1e-8,n=a.length,p=a.slice(),x=Array(n).fill(1/Math.sqrt(n));for(let it=0;it<5;it++){p[0]=a[0]-shift;for(let i=1;i<n;i++){let m=b[i-1]/p[i-1];p[i]=a[i]-shift-m*b[i-1];x[i]-=m*x[i-1];}x[n-1]/=p[n-1];for(let i=n-2;i>=0;i--)x[i]=(x[i]-b[i]*x[i+1])/p[i];let z=Math.sqrt(x.reduce((s,t)=>s+t*t,0));for(let i=0;i<n;i++)x[i]/=z;}return {E,c:x};}
function lanczos(g,init,m=100){
 let prev=new Float64Array(g.N),cur=Float64Array.from(init),a=[],b=[],tmp=new Float64Array(g.N),v0=Float64Array.from(cur);normalize(cur,g.wt);v0.set(cur);
 for(let k=0;k<m;k++){mv(g,cur,tmp);let bp=k?b[k-1]:0;for(let i=0;i<g.N;i++)tmp[i]-=bp*prev[i];let al=dot(cur,tmp,g.wt);a.push(al);for(let i=0;i<g.N;i++)tmp[i]-=al*cur[i];let bl=normalize(tmp,g.wt);b.push(bl);[prev,cur,tmp]=[cur,tmp,prev];if(bl<1e-14)break;}
 const {E,c}=tridiagGround(a,b.slice(0,-1));
 prev.fill(0);cur.set(v0);let out=new Float64Array(g.N);for(let k=0;k<a.length;k++){for(let i=0;i<g.N;i++)out[i]+=c[k]*cur[i];if(k+1<a.length){mv(g,cur,tmp);let bp=k?b[k-1]:0;for(let i=0;i<g.N;i++)tmp[i]=(tmp[i]-bp*prev[i]-a[k]*cur[i])/b[k];[prev,cur,tmp]=[cur,tmp,prev];}}
 normalize(out,g.wt);mv(g,out,tmp);let en=dot(out,tmp,g.wt),var0=0;for(let i=0;i<g.N;i++){let x=tmp[i]-en*out[i];var0+=g.wt[i]*x*x}if(dot(out,v0,g.wt)<0)for(let i=0;i<g.N;i++)out[i]=-out[i];return{out,E:en,var0,Ritz:E,steps:a.length};
}
function q5Proof(g,q){
 const {M,ell,rows,b,last,idx,pen}=g,gg=g.g;let V=q.map(BigInt);if(V.length!==rows.length||V.some(x=>x<=0n))throw Error("positive");let get=x=>{let i=idx.get(x);return i===undefined?0n:V[i]},bad=0,min=null,boundary=0;
 for(let [i,{x,n,n0}]of rows.entries()){let l=Math.floor(x/b)+n0*last,r=x*b%(b*last)+Math.floor(x/last),v=V[i],h=D*BigInt(n)*v-2n*D*(get(l)+get(r))-2n*gg*(n<M?get(x+1):0n)-2n*gg*BigInt(n0)*(n0&&n>1?get(x-1):0n),z=h-2n*ell*v;
 if(n===M){z=z*pen[n-n0]-2n*gg*gg*BigInt(n0+1)*v;boundary++;}else z*=D;
 if(z<0n)bad++;if(min===null||z<min)min=z;}
 return {M,ell:String(ell),dim:V.length,boundary,bad,min:String(min),pmin:String(cfPen(M,ell,gg).pmin)};
}
function q5Candidate(M,ell,steps=120){let g=q5Graph(M,ell),F=[1];for(let i=1;i<=M;i++)F.push(F[i-1]*i);let init=g.rows.map(({fac})=>fac.reduce((s,n,j)=>s*(j===0?2.4:.5)**n/Math.sqrt(F[n]),1)),v=lanczos(g,init,steps),ma=v.out.reduce((s,x)=>Math.max(s,x),0),q=g.rows.map(({fac},i)=>String(BigInt(Math.round(v.out[i]/ma*fac.reduce((s,n)=>s*Math.sqrt(F[n]),1)*1e24))));let r;try{r=q5Proof(g,q)}catch(e){r={error:e.message,minQ:q.reduce((s,x)=>BigInt(x)<s?BigInt(x):s,BigInt(q[0])).toString()}}return {q,r,e:v.E,var:v.var0,Ritz:v.Ritz,steps:v.steps}};

function q5Polish(M,ell,steps=800){
 let g=q5Graph(M,ell),F=[1];for(let i=1;i<=M;i++)F.push(F[i-1]*i);
 let init=g.rows.map(({fac})=>fac.reduce((s,n,j)=>s*(j===0?2.5:.5)**n/Math.sqrt(F[n]),1)),v=lanczos(g,init,140),x=Float64Array.from(v.out,a=>Math.abs(a)+1e-20),y=new Float64Array(g.N);
 let sh=30;for(let k=0;k<steps;k++){mv(g,x,y);let ma=0;for(let i=0;i<g.N;i++){y[i]=sh*x[i]-y[i];if(!(y[i]>0))throw Error("power");ma=Math.max(ma,y[i]);}for(let i=0;i<g.N;i++)y[i]/=ma;[x,y]=[y,x];}
 let q=g.rows.map(({fac},i)=>String(BigInt(Math.round(x[i]*fac.reduce((s,n)=>s*Math.sqrt(F[n]),1)*1e32))));let r=q5Proof(g,q);return {q,r};
}

function relativeGraph(gen,selected=[]){
 const Nsites=30n,bits=5n,last=bits*(Nsites-1n),mask=(1n<<(bits*Nsites))-1n,L=x=>(x>>bits)|((x&31n)<<last),R=x=>((x<<bits)&mask)|(x>>last);
 let X=[0n],Y=[0n],idx=new Map([[0n,0]]),level=[1],front=0,end=1;
 function canon(x,y){return x<=y?[x,y]:[y,x]}
 function nb(x,y){return [canon(L(x),R(y)),canon(R(x),L(y)),canon(x+1n,y+1n),...(x&31n?[canon(x-1n,y-1n)]:[])]}
 for(let k=1;k<=gen;k++){for(let i=front;i<end;i++)for(let [x,y]of nb(X[i],Y[i]))if(!idx.has(x)){idx.set(x,X.length);X.push(x);Y.push(y)}front=end;end=X.length;level.push(end);}
 for(let [a,b]of selected){let x=BigInt(a),y=BigInt(b);if(!idx.has(x)){idx.set(x,X.length);X.push(x);Y.push(y)}}
 let rankMax=gen+selected.length;let N=X.length,ind=new Int32Array(N*4).fill(-1),w=new Float64Array(N*4),dia=new Float64Array(N),wt=new Uint8Array(N),off=new Float64Array(N),n0a=new Uint8Array(N),F=[1],rawFac=new Float64Array(N),init=new Float64Array(N);
 for(let i=1;i<=40;i++)F.push(F[i-1]*i);let maxRank=0;
 for(let i=0;i<N;i++){let x=X[i],y=Y[i],n=0,f=1,start=1,z=x,j=0;while(z){let m=Number(z&31n),dist=Math.min(j,30-j);n+=m;f*=F[m];start*=(j===0?2.2:.8**dist)**m;z>>=bits;j++}dia[i]=n*.5;maxRank=Math.max(maxRank,n);rawFac[i]=f;n0a[i]=Number(x&31n);wt[i]=x===y?1:2;init[i]=start/Math.sqrt(f);
 let y0=nb(x,y),n0=n0a[i],ww=[-1,-1,-GG*Math.sqrt(n0+1),-GG*Math.sqrt(n0)];for(let j=0;j<y0.length;j++){let k=idx.get(y0[j][0]);if(k!==undefined){ind[i*4+j]=k;w[i*4+j]=ww[j]}}}
 return {N,gen,maxRank,X,Y,idx,L,R,nb,level,ind,w,dia,wt,n0a,rawFac,init};
}
function relativeCandidate(gen,steps=100){
 let g=relativeGraph(gen),v=lanczos(g,g.init,steps),max=v.out.reduce((s,a)=>Math.max(s,Math.abs(a)),0),q=Array.from(v.out,(x,i)=>String(BigInt(Math.round(x/max*Math.sqrt(g.rawFac[i])*1e22))));
 return {q,e:v.E,var:v.var0,ritz:v.Ritz,N:g.N,levels:g.level,steps:v.steps};
}
function relativeExact(g,q,pole){
 let V=q.map(BigInt),{N,X,Y,idx,L,R,nb,gen,wt,maxRank}=g;if(V.length!==N)throw Error("q");let get=x=>V[idx.get(x)]??0n,qmap=(x,y)=>x<=y?get(x):get(y),outside=new Map(),F=[1n];for(let i=1;i<=maxRank+1;i++)F.push(F[i-1]*BigInt(i));
 let Z=0n,H=0n,RR=0n,leak=0n,expanded=0n,expandedLeak=0n,zero=0;
 function row(x,y,v,inward){let n=0n,f=1n,key=x,n0=x&31n,W=x===y?1n:2n;while(key){let m=key&31n;n+=m;f*=F[Number(m)];key>>=5n}if(n>BigInt(maxRank+1)||F[maxRank+1]%f)throw Error("factorial");let Wf=W*F[maxRank+1]/f;
 let h=D*n*v-2n*D*(qmap(L(x),R(y))+qmap(R(x),L(y)))-2n*G*(qmap(x+1n,y+1n)+(n0?n0*qmap(x-1n,y-1n):0n));
 RR+=Wf*h*h;if(inward){Z+=Wf*v*v;H+=Wf*v*h;expanded+=W;if(!v)zero++}else {leak+=Wf*h*h;expandedLeak+=W}}
 for(let i=0;i<N;i++){for(let [x,y]of nb(X[i],Y[i]))if(!idx.has(x))outside.set(x,y);row(X[i],Y[i],V[i],true)}
 for(let [x,y]of outside)row(x,y,0n,false);
 const S=2n*D,VN=RR*Z-H*H,VD=S*S*Z*Z;if(VN<0n)throw Error("variance");
 const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b);
 let U=ceil(H*D,S*Z),Tn=null,Td=null,LL=null;
 if(pole!==null&&pole!==undefined){let pn=pole*S*Z-D*H;if(pn<=0n)throw Error("mean not below pole");Tn=pole*S*H-D*RR;Td=S*pn;LL=floor(Tn*D,Td);}
 return {gen,maxRank,rows:N,expanded:String(expanded),exterior:outside.size,expandedLeak:String(expandedLeak),zero,Z:String(Z),H:String(H),R:String(RR),leak:String(leak),variance24:String(ceil(VN*10n**24n,VD)),L:LL===null?null:String(LL),U:String(U),width12:LL===null?null:String(U-LL),pole:pole===null?null:String(pole),Tn:Tn===null?null:String(Tn),Td:Td===null?null:String(Td)};
}

function omittedScores(g,q){
 let {N,X,Y,idx,L,R,nb}=g,Q=q.map(Number),max=Q.reduce((s,a)=>Math.max(s,Math.abs(a)),0),outside=new Map(),get=(x,y)=>{let i=idx.get(x<=y?x:y);return i===undefined?0:Q[i]/max},F=[1];for(let i=1;i<=40;i++)F.push(F[i-1]*i);for(let j=0;j<N;j++)for(let [x,y]of nb(X[j],Y[j]))if(!idx.has(x))outside.set(x,y);
 let r=[],total=0;for(let [x,y]of outside){let z=x,f=1,n=0,n0=Number(x&31n);while(z){let a=Number(z&31n);f*=F[a];n+=a;z>>=5n}
 let h=-(get(L(x),R(y))+get(R(x),L(y)))-GG*(get(x+1n,y+1n)+(n0?n0*get(x-1n,y-1n):0));let w=(x===y?1:2)*h*h/f;total+=w;r.push({x,y,w,n});}
 r.sort((a,b)=>b.w-a.w||(a.x<b.x?-1:1));
 return {r,total};
}
function adaptiveStep(gen,selected,q,cap,steps){
 let g=relativeGraph(gen,selected),{r,total}=omittedScores(g,q),take=Math.min(cap,r.length),extra=r.slice(0,take),covered=extra.reduce((s,z)=>s+z.w,0)/total;let maxrank=extra.reduce((m,x)=>Math.max(m,x.n),0),sel=selected.concat(extra.map(z=>[String(z.x),String(z.y)]));
 let b=relativeGraph(gen,sel),init=new Float64Array(b.N);for(let i=0;i<g.N;i++)init[i]=Number(q[i])/Math.sqrt(g.rawFac[i])/1e22;
 let v=lanczos(b,init,steps),max=v.out.reduce((s,a)=>Math.max(s,Math.abs(a)),0),q2=Array.from(v.out,(x,i)=>String(BigInt(Math.round(x/max*Math.sqrt(b.rawFac[i])*1e22))));
 let proof=relativeExact(b,q2,-3637000000000n);return {q:q2,selected:sel,e:v.E,ritz:v.Ritz,var:v.var0,proof,covered,maxrank,steps:v.steps};
}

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

let pole=q5Polish(18,-3637000000000n,350);if(pole.r.bad||sha256Ascii(JSON.stringify(pole.q))!=="54769ab63e4ace1ab59118b7ff4f664a183cd387d36b446d840f21d25150ccb5")throw Error("pole");console.log(JSON.stringify(pole.r));
let a=relativeCandidate(17,110);if(sha256Ascii(JSON.stringify(a.q))!=="c4a70eb4d8913ea161310272c1a2c370baf6473bf2f71181e1266e1e66cb34f6")throw Error("Gen17 q");console.log(JSON.stringify(relativeExact(relativeGraph(17),a.q,-3640000000000n)));
let selected=[];for(let [j,cap,hash,sh]of [[1,40000,"5cba64ab3c7cb0b473002c82357aa479354fc09702aa9e23befcb3e932cb4081","c053051ea21578e634706837e3c1ca3e0792a4b8da1b591fa5c17399a7428fa9"],[2,70000,"46ad208c74bf547995667c997b25fb65c114e7856e0a04c3f3ebee9a209d0948","e817733589cac2f753e767f84e63e1b6756a1076b9a71e93fbfff546c048ef18"],[3,100000,"546f7497bd2b4e4437b308aba1be0a7800c9297d6f6388c41d9d3682631a206a","60fd45176dedf34f84bc027dddf9cb5bb97a8be955b2ac81a3fdd0ab2a7bf0ff"]]){a=adaptiveStep(17,selected,a.q,cap,75);selected=a.selected;if(sha256Ascii(JSON.stringify(a.q))!==hash||sha256Ascii(JSON.stringify(selected))!==sh)throw Error("adaptive"+j);console.log(JSON.stringify(a.proof));}
```

## Stronger bare vacuum and all-momentum gap from the exact scalar Schur identity
Since E0≤U<ell and QH0Q≥ell, ground vacuum coefficient a≠0. Exact Q eigenrow gives Qψ=g a (QH0Q−E0)^−1|origin-one-phonon>. Vacuum row gives E0=−2−g²⟨e1,(QH0Q−E0)^−1e1⟩. For positive A=QH0Q−E0≥(ell−E0)I, functional calculus A^-2≤A^-1/(ell−E0). Therefore (1−p)/p=g²⟨e1,A^-2e1⟩≤(−2−E0)/(ell−E0)=1+(−2−ell)/(ell−E0)≤(−2−U)/(ell−U), since ell<−2. Hence p≥(ell−U)/[(ell−U)+(−2−U)]. Using Ad3 outward U−3.654251270212 and ell−3.637, exact scaled Δ17251270212/10^12, p≥.010320816029; all-momentum gap≥Δ c p/(Δ+c) with c=.043 gives .000127068341 t by exact directed floor, ~57× stronger than crude norm bound. For c guard (.2094)^2−(.21)^4/12−.043>0 exact integer numerator 823551000000000000000000000000 after multiplying denominator 12*10^32. No exact first excited momentum or transport phase inference. Upper p also follows vacuum row square as above if desired. This uses same certified k0 pole and U, independently of weak Temple lower precision.
## Ad4 and fine exact Q5 pole — original width gate PASS
Ad4 added 140000 highest omitted residual orbits, total530921 (1,061,390 actual reflection-expanded), max total rank21, full external 508044 orbit rows /1,015,966 expanded. Coverage 0.9999999999758098 of previous omitted squared residual, candidate Lanczos75. Full exact receipt with previous pole −3.637 (precision nonwin 0.001061759058):
{"gen":17,"maxRank":21,"rows":530921,"expanded":"1061390","exterior":508044,"expandedLeak":"1015966","zero":0,"Z":"816682881420830546700158912753282939345962629362364938284403973952","H":"-5968737658409546674513943036276103859336880063775913627325271659838874531737600","R":"43622658105563360511289991304942959207850052796034436423044674083417265763602543047086003200","leak":"59854286245261752312784373971274236218306514987441135943158509313718297522708399744000","variance24":"18322376900177514791","L":"-3655318383137","U":"-3654256624079","width12":"1061759058","pole":"-3637000000000","Tn":"-206060378292318000875569659070579735033587212128440697880648029749292419743240647086003200000000000000","Td":"56372757908850555633974209817447517068695795588142132489034306624053063475200000000000000000000000000"}
Exact signed physical upper −3.654256624079 (1.981194765µ above listed ED; VMC margin .000774414079). New Q5 stricter pole ell−3.63592 passed with same cut M18, numerical Lanczos+positive shifted power polish900, all exact rows:
{"M":18,"ell":"-3635920000000","dim":33648,"boundary":7315,"bad":0,"min":"146196128971984894874947409674240000000000000","pmin":"6556630811298"}
Pole q SHA-256 b1416441d9d94a118d8abe26e617101ee703f4de61538f8008cffb262e964d15. No reuse of numerical-only Q6 screen as proof.
Recompute exact Temple with identical Ad4 full-space Z,H,R and fine pole (no state or physical variance change):
{"gen":17,"maxRank":21,"rows":530921,"expanded":"1061390","exterior":508044,"expandedLeak":"1015966","zero":0,"Z":"816682881420830546700158912753282939345962629362364938284403973952","H":"-5968737658409546674513943036276103859336880063775913627325271659838874531737600","R":"43622658105563360511289991304942959207850052796034436423044674083417265763602543047086003200","leak":"59854286245261752312784373971274236218306514987441135943158509313718297522708399744000","variance24":"18322376900177514791","L":"-3655255847101","U":"-3654256624079","width12":"999223022","pole":"-3635920000000","Tn":"-218952851634482621692519776028936119369754873066196671315670616534544388731793863086003200000000000000","Td":"59900827956588543595718896320541699366670354146987549022422931791525703475200000000000000000000000000","globalGap12":"140927909","vacuumP12":"10962990613","k0Gap12":"18336624079"}
**Full oscillator interval [−3.655255847101,−3.654256624079], width .000999223022 t, original ≤.001 gate passes.** Listed nominal ED inside; no new ED numerical record, no error-band assertion. Old allowance L−3.6542661498 numerically stronger and retained separately; this is first rigorous exact interval and strongest dedicated exact U.
Fine actual k0 gap at least .018336624079. Refined vacuum Schur p≥.010962990613; all-momentum gap≥.000140927909 by same determinant/trace exact ratio with c=.043. Trial same coefficients in k=±1 sector gives E1≤U+.044 since c1≤.044 by 2(1−cos x)≤x² and π/15<.2095; hence full gap ≤.044999223022 using rigorous L (not assertion actual first sector or degeneracy).
Fine pole exact replay:
```javascript
{let p=q5Polish(18,-3635920000000n,900);if(p.r.bad||sha256Ascii(JSON.stringify(p.q))!=="b1416441d9d94a118d8abe26e617101ee703f4de61538f8008cffb262e964d15")throw Error("fine pole");console.log(JSON.stringify(p.r));}
```
Ad4 final exact replay after three selected stages: a=adaptiveStep(17,selected,a.q,140000,75), use extra.reduce maxrank (already in standalone), then exact proof with new pole by recalculating rational Temple from unchanged moments. Hashes appended when final integrity pass completes.

Final Ad4 state SHA256 ASCII JSON.stringify(q) f2235543a6107b3b02e9d4c0131e883103f2f3f0daf3abcdb6acd0e09ed3a7af; final selected list SHA 32fcaae2fbbfca08362654ba88e955d2f58fbcc25515b47e45ed1f43c5699c28. The selected list is pairs of decimal strings (canonical, reflected). Portable standalone replay extension after the earlier loop completes (a=Ad3, selected=a.selected):
```javascript
a=adaptiveStep(17,selected,a.q,140000,75);if(sha256Ascii(JSON.stringify(a.q))!=="f2235543a6107b3b02e9d4c0131e883103f2f3f0daf3abcdb6acd0e09ed3a7af"||sha256Ascii(JSON.stringify(a.selected))!=="32fcaae2fbbfca08362654ba88e955d2f58fbcc25515b47e45ed1f43c5699c28")throw Error("Ad4 hash");console.log(JSON.stringify(a.proof));
let fine=q5Polish(18,-3635920000000n,900);if(fine.r.bad||sha256Ascii(JSON.stringify(fine.q))!=="b1416441d9d94a118d8abe26e617101ee703f4de61538f8008cffb262e964d15")throw Error("fine pole");console.log(JSON.stringify(fine.r));
const Z=BigInt(a.proof.Z),H=BigInt(a.proof.H),R=BigInt(a.proof.R),B=2n*D,p=-3635920000000n,pn=p*B*Z-D*H,Tn=p*B*H-D*R,Td=B*pn,lower=-((-D*Tn+Td-1n)/Td),upper=BigInt(a.proof.U);
if(pn<=0n||String(lower)!=="-3655255847101"||String(upper-lower)!=="999223022")throw Error("final Temple");
let Delta=p-upper,c=43000000000n,pden=Delta-2n*D-upper,vac=Delta*D/pden,gap=Delta*Delta*c/((Delta+c)*pden);
if(String(vac)!=="10962990613"||String(gap)!=="140927909")throw Error("global gap");
console.log(JSON.stringify({lower:String(lower),upper:String(upper),width:String(upper-lower),vacuum:String(vac),globalGap:String(gap)}));
```
The author exact arithmetic was executed hosted across the four adaptive stages, fine pole and final rational Temple/caps. No claim independent audit, no repository writes, no benchmark machine/GPU.
