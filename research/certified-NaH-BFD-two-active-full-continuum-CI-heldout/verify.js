function molecular(){
const S=10n**45n,fl=(a,b)=>{if(b<0n){a=-a;b=-b}let q=a/b;return a<0n&&a%b!==0n?q-1n:q},ce=(a,b)=>-fl(-a,b),I=(a,b=1)=>[fl(BigInt(a)*S,BigInt(b)),ce(BigInt(a)*S,BigInt(b))],A=(a,b)=>[a[0]+b[0],a[1]+b[1]],N=a=>[-a[1],-a[0]],D=(a,b)=>A(a,N(b)),C=(a,n,d=1n)=>{n=BigInt(n);d=BigInt(d);return n>=0n?[fl(a[0]*n,d),ce(a[1]*n,d)]:[fl(a[1]*n,d),ce(a[0]*n,d)]},M=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return[fl(p.reduce((x,y)=>x<y?x:y),S),ce(p.reduce((x,y)=>x>y?x:y),S)]},Q=(a,b)=>{if(b[0]<=0n)throw Error("div");return M(a,[fl(S*S,b[1]),ce(S*S,b[0])])},sq=a=>{let u=a[0]**2n,v=a[1]**2n;return[fl(a[0]<=0n&&a[1]>=0n?0n:u<v?u:v,S),ce(u>v?u:v,S)]},sum=a=>a.reduce(A,I(0)),zero=I(0),one=I(1),P=(a,k)=>{let z=one;while(k--)z=M(z,a);return z};
const dec=s=>{let [a,b=""]=String(s).split("."),neg=a[0]==="-";if(neg)a=a.slice(1);return I(BigInt(a+b)*(neg?-1n:1n),10n**BigInt(b.length))};
function isqrt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
function root(a){if(a[0]<0n)throw Error("sqrt");let l=isqrt(a[0]*S),u=isqrt(a[1]*S);return[l,u*u===a[1]*S?u:u+1n]}
function atan(q){let l=0n,h=0n;for(let i=0;i<100;i++){let d=BigInt(2*i+1)*BigInt(q)**BigInt(2*i+1),a=I(1,d);if(i%2){l-=a[1];h-=a[0]}else{l+=a[0];h+=a[1]}}return[l,h+ce(S,201n*BigInt(q)**201n)]}
let pi=D(C(atan(5),16),C(atan(239),4)),sqrtpi=root(pi);
function expneg(x){if(x[0]<0n){if(x[1]<0n)throw Error("negative expected exp");x=[0n,x[1]]}if(x[0]>=180n*S)return[0n,1n];let h=0;while(x[1]>S/4n){x=[fl(x[0],2n),ce(x[1],2n)];h++}let t=one,v=one;for(let k=1;k<=40;k++){t=C(M(t,x),1,k);v=A(v,t)}let next=C(M(t,x),1,41);v=[v[0],v[1]+2n*next[1]];let z=Q(one,v);while(h--)z=M(z,z);return z}
let bc=new Map;
function boys(t){if(t[0]<0n)throw Error("Boys");if(t[1]===0n)return[one,I(1,3)];let key=t.join(",");if(bc.has(key))return bc.get(key);let z;if(t[0]>=30n*S){let x=Q(sqrtpi,C(root(t),2)),e=expneg(t),tail=Q(e,C(t,2)),f0=[x[0]-tail[1],x[1]],f1=Q(D(f0,e),C(t,2));z=[f0,f1]}else{let term=one,s0=one,s1=I(1,3);for(let k=1;k<=220;k++){term=C(M(term,t),1,k);let e0=C(term,1,2*k+1),e1=C(term,1,2*k+3);s0=k%2?D(s0,e0):A(s0,e0);s1=k%2?D(s1,e1):A(s1,e1);if(term[1]<=2n&&BigInt(k)*S>t[1]){let n=C(M(term,t),1,k+1),e0=C(n,1,2*k+3),e1=C(n,1,2*k+5);s0=k%2?[s0[0],s0[1]+e0[1]]:[s0[0]-e0[1],s0[1]];s1=k%2?[s1[0],s1[1]+e1[1]]:[s1[0]-e1[1],s1[1]];z=[s0,s1];break}if(k===220)throw Error("Boys tail")}}if(z[0][0]<0n||z[1][0]<0n)throw Error("Boys positivity");bc.set(key,z);return z}
const R=dec("3.566669087504098"),origin=[zero,zero,zero],Hc=[zero,zero,R],addv=(a,b)=>a.map((x,i)=>A(x,b[i])),subv=(a,b)=>a.map((x,i)=>D(x,b[i])),scalev=(a,b)=>a.map(x=>M(x,b)),norm=a=>sum(a.map(sq)),dist=(a,b)=>norm(subv(a,b)),iszero=a=>a.every(x=>x[0]===0n&&x[1]===0n);
let orb=[];for(let x of [".02",".04",".08",".16",".32",".64","1.28","2.56"])orb.push({a:dec(x),r:origin,tag:"Na"+x});for(let x of [".04",".12",".36","1.08","3.24","9.72","29.16"])orb.push({a:dec(x),r:Hc,tag:"H"+x});orb.push({a:dec(".16"),r:[zero,zero,dec(".6")],tag:"Na axial"},{a:dec(".6"),r:[zero,zero,D(R,dec(".5"))],tag:"H axial"});for(let [r,a,tag]of [[origin,dec(".32"),"Na"],[Hc,dec(".75"),"H"]])for(let [x,y]of [[".7","0"],["-.7","0"],["0",".7"],["0","-.7"]])orb.push({a,r:addv(r,[dec(x),dec(y),zero]),tag:tag+x+","+y});if(orb.length!==25)throw Error("basis");
const PA=dec("5.358387170"),PB=dec("3.679189750"),PC=dec("1.605076730"),PD=dec("-2.077647890"),PG=dec("1.323893670"),PGc=dec("10.696402340"),PP=dec("1.140520200"),PPc=dec("10.112388530");
let n=orb.length,pp=[],pm=Array.from({length:n},()=>Array(n).fill(-1));
function inv32(p){return Q(one,M(p,root(p)))}
function prim(i,j){let a=orb[i].a,b=orb[j].a,ar=orb[i].r,br=orb[j].r,p=A(a,b),ab=Q(M(a,b),p),r2=dist(ar,br),Pc=scalev(addv(scalev(ar,a),scalev(br,b)),Q(one,p)),K=expneg(M(ab,r2)),S0=M(K,inv32(p)),T=M(M(ab,D(I(3),C(M(ab,r2),2))),S0);
function attraction(beta,center,wantR){let z=A(p,beta),Pz=scalev(Pc,Q(p,z)),fac=M(K,expneg(M(Q(M(p,beta),z),norm(Pc)))),t=M(z,dist(Pz,center)),[f0,f1]=boys(t),pref=Q(C(fac,2),M(sqrtpi,z));return wantR?M(Q(pref,z),D(M(A(one,t),f0),M(t,f1))):M(pref,f0)}
let nuclearH=N(attraction(zero,Hc,false)),zC=A(p,PC),kC=expneg(M(Q(M(p,PC),zC),norm(Pc))),gC=M(PD,M(M(K,kC),inv32(zC))),liLocal=sum([N(attraction(zero,origin,false)),attraction(PA,origin,false),M(PA,attraction(PB,origin,true)),gC]);
let z=A(p,PG),aa=norm(ar),bb=norm(br),u=C(M(a,root(aa)),2),v=C(M(b,root(bb)),2),x=A(M(a,aa),M(b,bb)),P0;
if(iszero(ar)||iszero(br)){let e=expneg(D(x,Q(sq(A(u,v)),C(z,4))));P0=M(PGc,M(e,inv32(z)))}else{let ep=expneg(D(x,Q(sq(A(u,v)),C(z,4)))),em=expneg(D(x,Q(sq(D(u,v)),C(z,4))));P0=M(PGc,Q(D(ep,em),M(M(u,v),root(z))))}
let P1=zero;if(!iszero(ar)&&!iszero(br)){let zp=A(p,PP),w=Q(M(u,v),C(zp,2)),ep=expneg(D(x,Q(sq(A(u,v)),C(zp,4)))),em=expneg(D(x,Q(sq(D(u,v)),C(zp,4)))),f=Q(A(M(D(w,one),ep),M(A(w,one),em)),C(sq(w),2)),ang=Q(sum(ar.map((x,k)=>M(x,br[k]))),M(root(aa),root(bb)));P1=C(M(PPc,M(inv32(zp),M(ang,f))),3)}let h=sum([T,nuclearH,liLocal,P0,P1]);return {i,j,p,Pc,K,S0,h,T,nuclearH,liLocal,P0,P1}}
for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let k=pp.length;pp.push(prim(i,j));pm[i][j]=pm[j][i]=k}
let m=pp.length,eri=Array.from({length:m},()=>Array(m));for(let i=0;i<m;i++)for(let j=0;j<=i;j++){let a=pp[i],b=pp[j],s=A(a.p,b.p),t=M(Q(M(a.p,b.p),s),dist(a.Pc,b.Pc)),f=boys(t)[0],v=Q(C(M(M(a.K,b.K),f),2),M(M(sqrtpi,M(a.p,b.p)),root(s)));eri[i][j]=eri[j][i]=v}
const o=(i,j)=>pp[pm[i][j]].S0,h=(i,j)=>pp[pm[i][j]].h,g=(i,j,k,l)=>eri[pm[i][j]][pm[k][l]],mid=a=>Number(a[0]+a[1])/2/Number(S);
const pairs=[];for(let i=0;i<n;i++)for(let j=0;j<=i;j++)pairs.push([i,j]);
const G=(i,j,k,l)=>C(A(M(o(i,k),o(j,l)),M(o(i,l),o(j,k))),2);
const Ham=(i,j,k,l)=>A(C(sum([M(h(i,k),o(j,l)),M(o(i,k),h(j,l)),M(h(i,l),o(j,k)),M(o(i,l),h(j,k)),g(i,k,j,l),g(i,l,j,k)]),2),Q(G(i,j,k,l),R));
let status={orb:n,pairs:m,boysCache:bc.size,ERI:m*(m+1)/2};return {S,orb,pp,pm,eri,pairs,G,Ham,o,h,g,mid,status,fl,ce,I,A,N,D,C,M,Q,sum,zero,R}
}
function solveFixed(md){
let {S,orb,pp,pairs,G,Ham,o,h,g,mid,status,fl,ce,I,A,C,M,sum,zero}=md,n=orb.length,m=pairs.length;
const norm1=Array.from({length:n},(_,i)=>Math.sqrt(mid(o(i,i)))),ov=Array.from({length:n},(_,i)=>Float64Array.from({length:n},(_,j)=>mid(o(i,j))/norm1[i]/norm1[j])),one=Array.from({length:n},(_,i)=>Float64Array.from({length:n},(_,j)=>mid(h(i,j))/norm1[i]/norm1[j]));
function matvec(a,x){return Float64Array.from(a,row=>{let v=0;for(let j=0;j<x.length;j++)v+=row[j]*x[j];return v})}
function dot(a,b){let s=0;for(let i=0;i<a.length;i++)s+=a[i]*b[i];return s}
function cholesky(a){let n=a.length,L=Array.from({length:n},()=>new Float64Array(n)),min=Infinity;for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let v=a[i][j];for(let k=0;k<j;k++)v-=L[i][k]*L[j][k];if(i===j){if(!(v>0&&Number.isFinite(v)))throw Error("factor "+i+" "+v);min=Math.min(min,v);L[i][i]=Math.sqrt(v)}else L[i][j]=v/L[j][j]}return {L,min}}
function solve(L,b){let n=b.length,x=b.slice();for(let i=0;i<n;i++){let s=x[i];for(let j=0;j<i;j++)s-=L[i][j]*x[j];x[i]=s/L[i][i]}for(let i=n-1;i>=0;i--){let s=x[i];for(let j=i+1;j<n;j++)s-=L[j][i]*x[j];x[i]=s/L[i][i]}return x}
function normalize(x,ov){let z=Math.sqrt(dot(x,matvec(ov,x)));if(!(z>0&&Number.isFinite(z)))throw Error("normalization");return x.map(v=>v/z)}
function it(H,O,x,shift,k){let A=H.map((row,i)=>Float64Array.from(row,(v,j)=>v-shift*O[i][j])),{L,min}=cholesky(A);for(let i=0;i<k;i++)x=normalize(solve(L,matvec(O,x)),O);return {x,min}}
let ge=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>Array.from({length:n},(_,k)=>Float64Array.from({length:n},(_,l)=>mid(g(i,j,k,l))/(norm1[i]*norm1[j]*norm1[k]*norm1[l])))));
let c=new Float64Array(n);c[10]=1;c=normalize(c,ov);let minHF=Infinity,trace=[];
for(let t=0;t<40;t++){let f=one.map((row,i)=>Float64Array.from(row,(v,j)=>{let b=0;for(let k=0;k<n;k++)for(let l=0;l<n;l++)b+=c[k]*c[l]*ge[i][j][k][l];return v+b})),a=it(f,ov,c,-2,30);minHF=Math.min(minHF,a.min);let z=a.x,sign=dot(c,matvec(ov,z))>=0?1:-1;c=normalize(c.map((v,i)=>(v+sign*z[i])/2),ov);if(t===0||t===39)trace.push([t,dot(c,matvec(f,c))])}
function round(x){let max=Math.max(...x.map(Math.abs));if(!(max>0))throw Error("round");return Array.from(x,z=>BigInt(Math.round(z/max*1e12)))}
let hc=round(c.map((x,i)=>x/norm1[i])),hq=pairs.map(([i,j])=>hc[i]*hc[j]*(i===j?1n:2n));
let diag=pairs.map(([i,j])=>Math.sqrt(mid(G(i,j,i,j)))),O=Array.from({length:m},()=>new Float64Array(m)),H=Array.from({length:m},()=>new Float64Array(m));
for(let a=0;a<m;a++)for(let b=0;b<=a;b++){let [i,j]=pairs[a],[k,l]=pairs[b],g=mid(G(i,j,k,l))/(diag[a]*diag[b]),h=mid(Ham(i,j,k,l))/(diag[a]*diag[b]);O[a][b]=O[b][a]=g;H[a][b]=H[b][a]=h}
let start=normalize(Float64Array.from(hq,(x,i)=>Number(x)*diag[i]),O),ci=it(H,O,start,-1.2,100),cq=round(ci.x.map((x,i)=>x/diag[i]));
function exact(q){let norm=zero,num=zero;for(let a=0;a<m;a++)for(let b=0;b<=a;b++){let c=q[a]*q[b]*(a===b?1n:2n);if(c===0n)continue;let [i,j]=pairs[a],[k,l]=pairs[b];norm=A(norm,C(G(i,j,k,l),c));num=A(num,C(Ham(i,j,k,l),c))}if(norm[0]<=0n)throw Error("exact norm");let v=num.flatMap(x=>norm.map(y=>[fl(x*S,y),ce(x*S,y)])),E=[v.map(x=>x[0]).reduce((a,b)=>a<b?a:b),v.map(x=>x[1]).reduce((a,b)=>a>b?a:b)],T=10n**12n;return {norm:norm.map(String),num:num.map(String),E:E.map(String),ticks:[fl(E[0]*T,S),ce(E[1]*T,S)].map(String)}}
let hr=exact(hq),cr=exact(cq),upper=BigInt(cr.ticks[1]),gain=BigInt(hr.ticks[0])-upper;
return {status,trace,minHF,minCI:ci.min,orb:orb.map(x=>({tag:x.tag,a:x.a.map(String),r:x.r.map(v=>v.map(String))})),hc:hc.map(String),hq:hq.map(String),cq:cq.map(String),hf:hr,ci:cr,strictGainTicks:gain.toString(),primary:upper<=-743520000000n,binding:upper<=-712144981912n,correlation:gain>=2000000000n}
}

const r=solveFixed(molecular()); console.log(JSON.stringify(r,null,2));
