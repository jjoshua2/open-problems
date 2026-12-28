/* SPDX-License-Identifier: Apache-2.0
 * H10 open chain R=10 bohr, neutral 5 up/5 down, full all electron.
 * Fixed 406D Slater-product dispersion span, original q preserved.
 * Run: node verify-hchain-h10.mjs
 * Optional --matrices emits full exact lower-triangle intervals.
 * No data input, external references, optimizer or expected score.
 * Exact direct rational kernels, spin-permanent/marginal numerator
 * factorization includes all 14,399 nonidentity exchange permutations.
 * Exact identity subtraction before rounding; streamed trial contractions;
 * full Gram/shift interval LDL in lower-triangle storage.
 * Built-in brute numerator checks on H4/H6/H8. Row fingerprints are
 * deterministic non-cryptographic diagnostics; proof uses exact intervals.
 */
const emitMatrices=typeof process!=='undefined'&&process.argv.includes('--matrices');
const result=(()=>{const gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b){let t=a%b;a=b;b=t}return a||1n},Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},Z=Q(0),O=Q(1),A=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),N=a=>[-a[0],a[1]],S=(a,b)=>A(a,N(b)),M=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),D=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>n<0?pow([a[1],a[0]],-n):Q(a[0]**BigInt(n),a[1]**BigInt(n)),mul=(...a)=>a.reduce(M,O),sum=a=>a.reduce(A,Z),fact=n=>{let a=1n;for(let i=2;i<=n;i++)a*=BigInt(i);return a},comb=(n,k)=>fact(n)/(fact(k)*fact(n-k)),prod=a=>a.reduce(M,O),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1];
const P=10n**45n,F=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),C=(n,d)=>-F(-n,d),I=a=>[F(a[0]*P,a[1]),C(a[0]*P,a[1])],iz=I(Z),io=I(O),ia=(a,b)=>[a[0]+b[0],a[1]+b[1]],inn=a=>[-a[1],-a[0]],is=(a,b)=>ia(a,inn(b)),min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y),im=(a,b)=>{let z=a.flatMap(x=>b.map(y=>x*y));return[F(min(z),P),C(max(z),P)]},id=(a,b)=>{if(b[0]<=0n)throw Error('denom');let lo=a.flatMap(x=>b.map(y=>F(x*P,y))),hi=a.flatMap(x=>b.map(y=>C(x*P,y)));return[min(lo),max(hi)]},mid=a=>Number(a[0]+a[1])/Number(2n*P),sym=a=>[-a[1],a[1]],str=a=>a.map(String);
function cache(f){let m=new Map;return(...a)=>{let k=a.join(',');if(!m.has(k))m.set(k,f(...a));return m.get(k)}}function accum(map,k,t){if(!t[0])return;map.set(k,A(map.get(k)||Z,t))}const vec=k=>k.split(',').map(Number);
const exBase=sum(Array.from({length:43},(_,j)=>Q((-1)**j,fact(j)))),exLower=S(exBase,Q(1,fact(43))),expI=cache(n=>[I(pow(exLower,n))[0],I(pow(exBase,n))[1]]);
const orbitals=[[[0,0,0,0,O]],[[1,0,0,0,O],[1,0,0,1,Q(1,4)]],[[0,1,0,0,O],[0,1,0,1,Q(1,4)]],[[0,0,1,0,O],[0,0,1,1,Q(1,4)]],[[1,0,1,0,O]],[[0,1,1,0,O]],[[0,0,2,0,O],[2,0,0,0,Q(-1,2)],[0,2,0,0,Q(-1,2)]]];
const ns=[O,Q(87,32),Q(87,32),Q(87,32),Q(3,2),Q(3,2),Q(9,2)],ts=[Z,Q(19,16),Q(19,16),Q(19,16),O,O,Q(3)];
const transform=cache((x,y,z,r)=>{let init=[[[2,O]],[[2,Q(-1,2)],[3,Q(2)]],[[3,Q(-3)],[4,Q(6)]]][r],a=new Map(init.map(([n,v])=>[[0,0,0,n].join(),v]));for(let [k,e]of [x,y,z].entries())for(let i=0;i<e;i++){let b=new Map;for(let [key,c]of a){let t=vec(key);if(t[k]){let v=t.slice();v[k]--;accum(b,v.join(),M(c,Q(t[k])))}let v=t.slice();v[k]++;v[3]++;accum(b,v.join(),M(c,Q(t[3],2)))}a=b}return a});
const charge=cache((i,j)=>{let a=new Map;if(i===j)a.set("0,0,0,0",ns[i]);for(let u of orbitals[i])for(let v of orbitals[j])for(let [k,c]of transform(...u.slice(0,4).map((x,p)=>x+v[p])))accum(a,k,N(mul(c,u[4],v[4])));return a});
const pole=cache(n=>{if(n===1)return new Map([[0,O]]);let a=new Map,j=n-1;for(let [k,c]of pole(j)){accum(a,k,M(c,Q(2*j-2-k,2*j)));accum(a,k+1,M(c,Q(1,2*j)))}return a});
const kernel=cache((x,y,z,n)=>{let f=Q(fact(2*x)*fact(2*y),2n**BigInt(x+y)*fact(x)*fact(y)),out=[];for(let rate of [0,2]){let a=new Map;if(rate){for(let j=1;j<=n;j++)for(let [k,c]of pole(j))accum(a,k-1,M(c,Q(-(2n**BigInt(k)))))}else a.set(-1,O);for(let step of [...Array(x+y).fill(2),...Array(z).fill(1)]){let b=new Map;for(let [k,c]of a){accum(b,k-step,M(c,Q(k)));if(rate)accum(b,k+1-step,M(c,Q(-rate)))}a=b}out.push(new Map([...a].map(([k,v])=>[k,M(v,f)])))}return out});
const W=cache((i,j,k,l,d)=>{let r=[Z,Z];for(let [ka,a]of charge(i,j))for(let [kb,b]of charge(k,l)){let u=vec(ka),v=vec(kb),[x,y,z,n]=u.map((q,s)=>q+v[s]);if(x%2||y%2||!a[0]||!b[0])continue;let sg=(-1)**(u[0]+u[1]+u[2]),ker=kernel(x/2,y/2,z,n);for(let q=0;q<2;q++)for(let [p,c]of ker[q])r[q]=A(r[q],mul(Q(sg),a,b,c,pow(Q(d),p)))}return ia(I(r[0]),im(I(r[1]),expI(2*d)))});
function makeStates(n){const st=[Array(n).fill(0)],q=[O];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let d=10*(j-i);for(let k=0;k<3;k++)for(let [a,b,c]of [[1+k,1+k,Q(-41*[1,1,-2][k],100*d**3)],[1+k,4+k,Q(8*[1,1,-1][k],5*d**4)],[4+k,1+k,Q(-8*[1,1,-1][k],5*d**4)]]){let s=Array(n).fill(0);s[i]=a;s[j]=b;st.push(s);q.push(c)}}
return [st,q]}
const Nsite=10,[st,q]=makeStates(Nsite);
const si=st.length;function direct(u,v){let d=u.map((a,i)=>a!==v[i]?i:-1).filter(i=>i>=0),sn=d.length?Z:prod(u.map(a=>ns[a])),h=I(d.length?Z:M(sn,sum(u.map(a=>D(ts[a],ns[a])))));for(let i=0;i<Nsite;i++)for(let j=i+1;j<Nsite;j++){if(d.some(a=>a!==i&&a!==j))continue;let m=prod(u.filter((a,k)=>k!==i&&k!==j).map(a=>ns[a]));h=ia(h,im(I(m),W(u[i],v[i],u[j],v[j],10*(j-i))))}return[I(sn),h]}
const f=[[O],[Z,O,Q(1,4)],[Z,O,Q(1,4)],[Z,O,Q(1,4)],[Z,Z,O],[Z,Z,O],[Z,Z,O]],Lf=[[Z],[Q(1,2),Q(1,2)],[Q(1,2),Q(1,2)],[Q(1,2),Q(1,2)],[Z,Q(2)],[Z,Q(2)],[Z,Q(2)]];
const radial=k=>Q(fact(k+2),2n**BigInt(k+1));
function massU(a,b,d,act){let p=f[a],r=act?Lf[b]:f[b],mass=Z,U=Z;if(d===0){for(let i=0;i<p.length;i++)for(let j=0;j<r.length;j++){mass=A(mass,mul(p[i],r[j],radial(i+j)));U=A(U,mul(p[i],r[j],Q(fact(i+j),2n**BigInt(i+j))))}return[I(mass),I(U)]}for(let i=0;i<p.length;i++)for(let j=0;j<r.length;j++){if(!p[i][0]||!r[j][0])continue;for(let k=0;k<=i+1;k++)for(let l=0;l<=j+1;l++){let s=i+j+2-k-l;mass=A(mass,mul(p[i],r[j],Q(2n*comb(i+1,k)*comb(j+1,l)*BigInt(d)**BigInt(k+l)*fact(k)*fact(l)*fact(s),fact(k+l+1)*2n**BigInt(s))))}U=A(U,mul(p[i],r[j],Q(BigInt(d)**BigInt(i+j))))}
return[im(I(mass),expI(d)),im(I(U),expI(d))]}
const mass=cache(massU);
function permutations(a){if(!a.length)return [[]];return a.flatMap((x,i)=>permutations(a.filter((_,j)=>i!==j)).map(p=>[x,...p]))}
const local=cache((a,b,d)=>{let [m,u]=mass(a,b,d,false),l=mass(a,b,d,true)[0];if(m[1]<=0n)throw Error('positive mass bound');return {m:m[1],l:C(l[1]*P,m[1]),c:C((u[1]+4n*m[1])*P,2n*m[1])}})
function engine(n){const sp=n/2,pp=permutations(Array.from({length:sp},(_,i)=>i)),nuclear=I(sum(Array.from({length:n-1},(_,i)=>Q(n-1-i,10*(i+1)))))[1];let descriptors=0,dirCalls=0,spinPermVisits=0;let memo=new Map;
function desc(u,v){let key=u.join()+':'+v.join();if(memo.has(key))return memo.get(key);descriptors++;
let cell=u.map((a,i)=>v.map((b,j)=>local(a,b,20*Math.abs(i-j))));let W=0n,A=0n,group=new Map,id=null;
for(let p of pp){spinPermVisits++;let a=p.map((j,i)=>cell[i][j]),m=a.reduce((x,y)=>x*y.m,1n),t=0n;for(let k of a)t+=k.l+BigInt(n-1)*k.c;for(let i=0;i<sp;i++)for(let j=i+1;j<sp;j++)t+=a[i].c<a[j].c?a[i].c:a[j].c;W+=m;A+=m*t;for(let k of a)group.set(k.c,(group.get(k.c)||0n)+m);if(p.every((j,i)=>j===i))id={m,t,c:a.map(k=>k.c)}}
if(!id)throw Error('identity');let g=[...group].sort((a,b)=>a[0]<b[0]?-1:a[0]>b[0]?1:0);if(g.reduce((a,b)=>a+b[1],0n)!==BigInt(sp)*W)throw Error('marginal mass');let o={W,A,g,id};memo.set(key,o);return o}
function cross(a,b){let sumW=b.reduce((x,y)=>x+y[1],0n),prefixW=0n,prefixC=0n,j=0,s=0n;for(let [c,w]of a){while(j<b.length&&b[j][0]<=c){prefixW+=b[j][1];prefixC+=b[j][0]*b[j][1];j++}s+=w*(prefixC+c*(sumW-prefixW))}return s}
function raw(u,v){dirCalls++;let a=desc(u.filter((_,i)=>i%2===0),v.filter((_,i)=>i%2===0)),b=desc(u.filter((_,i)=>i%2===1),v.filter((_,i)=>i%2===1)),allM=a.W*b.W,allH=nuclear*allM+a.A*b.W+b.A*a.W+cross(a.g,b.g),idM=a.id.m*b.id.m,idH=idM*(nuclear+a.id.t+b.id.t);for(let c of a.id.c)for(let d of b.id.c)idH+=idM*(c<d?c:d);let M=allM-idM,H=allH-idH;if(M<0n||H<0n)throw Error('negative exchange');return[M,H]}
function bounds(u,v){let [m,h]=raw(u,v);return[C(m,P**BigInt(n-1)),C(h,P**BigInt(n))]}
function brute(u,v){let M=0n,H=0n,oldM=0n,oldH=0n,visits=0;for(let up of pp)for(let dn of pp){if(up.every((j,i)=>j===i)&&dn.every((j,i)=>j===i))continue;let p=Array(n);for(let i=0;i<sp;i++){p[2*i]=2*up[i];p[2*i+1]=2*dn[i]+1}let a=p.map((k,i)=>local(u[i],v[k],10*Math.abs(i-k))),m=a.reduce((x,y)=>x*y.m,1n),t=nuclear;for(let k of a)t+=k.l+BigInt(n-1)*k.c;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)t+=a[i].c<a[j].c?a[i].c:a[j].c;M+=m;H+=m*t;oldM+=C(m,P**BigInt(n-1));oldH+=C(m*t,P**BigInt(n));visits++}return{M,H,oldM,oldH,visits}}
return {raw,bounds,brute,stats:()=>({n,spinPerms:pp.length,nonidentity:pp.length**2-1,dirCalls,descriptors,spinPermVisits})}}
function equivalence(){let out=[];for(let n of [4,6,8] ){let [st]=makeStates(n),e=engine(n),pairs=[];if(n===4){for(let i=0;i<st.length;i++)for(let j=0;j<=i;j++){pairs.push([i,j],[j,i])}}else if(n===6){for(let i=0;i<st.length;i++)pairs.push([0,i],[i,0],[i,i]);let seed=8712341;while(pairs.length<1024){seed=(Math.imul(seed,1664525)+1013904223)>>>0;let i=seed%st.length;seed=(Math.imul(seed,1664525)+1013904223)>>>0;pairs.push([i,seed%st.length])}}else{for(let k=0;k<16;k++){let i=Math.floor(k*(st.length-1)/15);pairs.push([0,i],[i,0],[i,i],[st.length-1,i])}let seed=8510372;while(pairs.length<128){seed=(Math.imul(seed,1664525)+1013904223)>>>0;let i=seed%st.length;seed=(Math.imul(seed,1664525)+1013904223)>>>0;pairs.push([i,seed%st.length])}}
let visits=0,maxMDiff=0n,maxHDiff=0n;for(let [i,j]of pairs){let [m,h]=e.raw(st[i],st[j]),b=e.brute(st[i],st[j]);if(m!==b.M||h!==b.H)throw Error('equivalence '+n+' '+i+' '+j);let mm=C(m,P**BigInt(n-1)),hh=C(h,P**BigInt(n));if(mm>b.oldM||hh>b.oldH)throw Error('outward grouping');maxMDiff=max([maxMDiff,b.oldM-mm]);maxHDiff=max([maxHDiff,b.oldH-hh]);visits+=b.visits}out.push({...e.stats(),checks:pairs.length,bruteVisits:visits,maxOldRoundingExcessNorm:String(maxMDiff),maxOldRoundingExcessH:String(maxHDiff)})}return out}
const equivalenceReceipt=equivalence(),eng=engine(Nsite),eBounds=eng.bounds;
function ld(a){let t=a.map(r=>r.map(x=>x.slice())),p=[];for(let k=0;k<t.length;k++){let d=t[k][k];p.push(str(d));if(d[0]<=0n)return {pass:false,pivots:p,firstBad:k};let l=[];for(let i=k+1;i<t.length;i++)l[i]=id(t[i][k],d);for(let i=k+1;i<t.length;i++)for(let j=k+1;j<=i;j++)t[i][j]=is(t[i][j],im(l[i],t[j][k]))}return{pass:true,pivots:p}}
let dh=[],G=[],H=[],directNum=iz,directDen=iz,fullNum=iz,fullDen=iz,maxNE=0n,maxHE=0n,norm00=0n,h00=0n;
for(let i=0;i<si;i++){dh.push([]);G.push([]);H.push([]);for(let j=0;j<=i;j++){let [s,h]=direct(st[i],st[j]);let a=eBounds(st[i],st[j]),b=eBounds(st[j],st[i]),n=min([a[0],b[0]]),e=min([a[1],b[1]]);maxNE=max([maxNE,n]);maxHE=max([maxHE,e]);if(i===0&&j===0){norm00=n;h00=e}dh[i][j]=h;G[i][j]=ia(s,[-n,n]);H[i][j]=ia(h,[-e,e]);let w=I(mul(q[i],q[j],Q(i===j?1:2)));directNum=ia(directNum,im(h,w));directDen=ia(directDen,im(s,w));fullNum=ia(fullNum,im(H[i][j],w));fullDen=ia(fullDen,im(G[i][j],w))}}
let directE=id(directNum,directDen),fullE=id(fullNum,fullDen);
function get(a,i,j){return i>=j?a[i][j]:a[j][i]}
function fingerprint(a){let p=(1n<<127n)-1n,r=(1n<<61n)-1n;return a.map((v,i)=>{let q=BigInt(i+1),s=q,w=0n;for(let [lo,hi]of v){q=(q*1000003n+lo)%p;q=(q*1000003n+hi)%p;s=(s*1000033n+lo)%r;s=(s*1000033n+hi)%r;w=max([w,hi-lo])}return[String((q+p)%p),String((s+r)%r),String(w)]})}
// Choose the lower-pole grid solely from a fresh full trial upper.
let gram=ld(G),perm=[...Array(si).keys()].slice(1).concat([0]);
function prove(t){let x=perm.map((i,k)=>perm.slice(0,k+1).map(j=>is(get(H,i,j),im(I(t),get(G,i,j)))));return ld(x)}
if(!gram.pass)throw Error('Gram positivity');
const grid=10n**12n,upperGrid=F(fullE[1]*grid,P),tries=[];
function attempt(t){let r=prove(Q(t,grid));tries.push({shiftGrid:String(t),pass:r.pass,firstBad:r.firstBad??null,last:r.pivots.at(-1)});return r}
let low=null,proof=null,digits=0,rounded=0n,upperTotal=fullE[1]-BigInt(Nsite/2)*P;
for(let d=8;d>=6;d--){let unit=P/10n**BigInt(d),r=F(upperTotal+unit/2n,unit),lowerP=r*unit-unit/2n,t=lowerP/(P/grid)+BigInt(Nsite/2)*grid,got=attempt(t);if(got.pass){low=t;proof=got;digits=d;rounded=r;break}}
if(low===null)throw Error('6-decimal rounding not certified');
let lowerTotal=low-BigInt(Nsite/2)*grid,lowerAtP=lowerTotal*(P/grid);if(lowerAtP>upperTotal)throw Error('inconsistent bound');function fmt(t,d){let sign=t<0n?'-':'',a=t<0n?-t:t,b=10n**BigInt(d);return sign+String(a/b)+'.'+String(a%b).padStart(d,'0')}
return {instance:'Hchain/chain_10_O_R10_none',unit:'Ha total',method:'deterministic variational finite Slater-product dispersion basis',sigma:null,certifiedLower:fmt(lowerTotal,12),certifiedUpper:fmt(C(upperTotal,10n**30n),15),reportedEnergy:fmt(rounded,digits),reportedDigits:digits,lowerProof:proof,dim:si,equivalenceReceipt,exchangeStats:eng.stats(),states:st,q:q.map(str),directE:str(directE),fullElementwiseE:str(fullE),gram,tries,maxExchangeNorm:String(maxNE),maxExchangeH:String(maxHE),norm00:String(norm00),h00:String(h00),directNumerator:str(directNum),directNorm:str(directDen),fullNumerator:str(fullNum),fullNorm:str(fullDen),matrixFingerprints:{directH:fingerprint(dh),Gram:fingerprint(G),Hshift:fingerprint(H)},...(typeof emitMatrices!=='undefined'&&emitMatrices?{directH:dh.map(row=>row.map(str)),Gram:G.map(row=>row.map(str)),Hshift:H.map(row=>row.map(str))}:{}),scale:String(P)};})();
console.log(JSON.stringify(result,null,2));
