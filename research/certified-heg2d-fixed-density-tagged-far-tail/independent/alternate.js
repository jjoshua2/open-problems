const gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t;}return a<0n?-a:a;};
function q(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error('zero');if(b<0n){a=-a;b=-b;}let g=gcd(a,b);return[a/g,b/g];}
const P=s=>{let z=String(s);if(z.includes('/'))return q(...z.split('/'));let[a,b='']=z.split('.');return q(a+b,10n**BigInt(b.length));},A=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>q(a[0]*b[0],a[1]*b[1]),N=a=>q(-a[0],a[1]),S=(a,b)=>A(a,N(b)),D=(a,b)=>q(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>q(a[0]**BigInt(n),a[1]**BigInt(n)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.join('/'),abs=a=>a[0]<0n?N(a):a,min=(a,b)=>cmp(a,b)<=0n?a:b,max=(a,b)=>cmp(a,b)>=0n?a:b,sum=a=>a.reduce(A,q(0));
function ck(c,m){if(!c)throw Error(m);}
const comb=(n,k)=>{let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n+1-j)/BigInt(j);return x;},fac=[1n];for(let j=1;j<=64;j++)fac.push(fac[j-1]*BigInt(j));
function atan(d,n){let t=sum(Array.from({length:n},(_,j)=>q(j%2?-1:1,BigInt(2*j+1)*BigInt(d)**BigInt(2*j+1))));let s=A(t,q(n%2?-1:1,BigInt(2*n+1)*BigInt(d)**BigInt(2*n+1)));return[min(t,s),max(t,s)];}
const a=atan(5,32),b=atan(239,16),pi=[S(M(q(16),a[0]),M(q(4),b[1])),S(M(q(16),a[1]),M(q(4),b[0]))];
function sqrtI(x){let scale=10n**35n,lo=0n,hi=scale;while(hi*hi*x[1]<=x[0]*scale*scale)hi*=2n;while(hi-lo>1n){let m=(lo+hi)/2n;if(m*m*x[1]<=x[0]*scale*scale)lo=m;else hi=m;}return[q(lo,scale),q(hi,scale)];}
const ci=[D(q(1),sqrtI(pi[1])[1]),D(q(1),sqrtI(pi[0])[0])];
function low(x,scale=10n**18n){let n=x[0]*scale/x[1];if(x[0]<0n&&x[0]*scale%x[1])n--;return q(n,scale);}
function hor(H,y){return H.slice().reverse().reduce((r,c)=>A(M(r,y),c),q(0));}

function alternative(momentum,cert,prior,sel,src,full,abl){
const cc=(x,m)=>{if(!x)throw Error(m)},eq=(a,b)=>cmp(a,b)===0n,check=(a,b,m)=>cc(eq(a,P(b)),m),sc=10n**18n,dd=2n**44n,up=x=>q(x[0]>=0n?(x[0]*sc+x[1]-1n)/x[1]:x[0]*sc/x[1],sc),dn=x=>low(x,sc),pi0=prior.pi.map(P),sq=prior.sqrt3.map(P),a=P(prior.a[1]),a2=P(prior.a2[1]),F0=P(prior.F_inf);
cc(cmp(pi0[0],pi[0])<=0n&&cmp(pi0[1],pi[1])>=0n,"pi");cc(cmp(pow(sq[0],2),q(3))<0n&&cmp(pow(sq[1],2),q(3))>0n,"sqrt3");
function trig(x,o,n){return sum(Array.from({length:n},(_,k)=>M(q((-1n)**BigInt(k),fac[2*k+o]),pow(x,2*k+o))))}
function isqrt(n){let l=0n,h=1n;while(h*h<=n)h*=2n;while(h-l>1n){let m=(l+h)/2n;if(m*m<=n)l=m;else h=m}return l}
function sqrtHi(x){let n=(x[0]*sc*sc+x[1]-1n)/x[1];return q(isqrt(n)+1n,sc)}
let tangent=[];for(let k of [6,7,8,10,12,16]){let l=D(pi0[0],q(k)),h=D(pi0[1],q(k)),sl=trig(l,1,24),su=trig(h,1,25),cl=trig(h,0,24),cu=trig(l,0,25);let b0=dn(D(S(D(sl,cu),D(h,pow(cl,2))),M(q(2),sq[0]))),b1=up(D(S(D(su,cl),D(l,pow(cu,2))),M(q(2),sq[1]))),alpha=S(P(prior.fLower[k-3]),M(q(k),b1));let z=full.tangents.find(x=>x.k===k);check(b0,z.betaLower,"beta0");check(b1,z.betaUpper,"beta1");check(alpha,z.alpha,"alpha");tangent.push({k,alpha,b:b0})}
let curve=[];for(let s of cert.cert){let C=P(s.C);curve.push({C,b:D(q(1),C),lambda:q(1),shape:s.shape});for(let z of s.cuts)curve.push({C,b:P(z.b),lambda:P(z.lambda),shape:s.shape})}
let cfg=[...momentum.finite.filter(x=>sel.finite.includes(x.id)),...momentum.tdl.filter(x=>sel.tdl.some(t=>t.rs===x.rs&&t.pol===x.pol))],idx=0,stats={total:0,empty:0,strict:0,material:0,finiteStrict:0,TDLStrict:0},abStats={...stats},enh={strict:0,equal:0,worse:0,empty:0};
for(let c of cfg){let c0=P(c.c),s=src.find(s=>s.id===c.id),cover=c.id?sqrtHi(s.lattice==="square"?D(M(pi0[1],q(s.N)),q(2)):D(M(a2,q(s.N)),q(3))):null;
let curves=curve.map(z=>{let H=D(M(q(2),S(z.C,c0)),z.lambda),ib=D(q(1),z.b);cc(H[0]>=0n,"reserve");return{...z,H,ib,I:A(H,ib)}});
let I=curves.reduce((a,b)=>cmp(a.I,b.I)<=0n?a:b);
for(let rr of sel.R){let r=P(rr),r2=pow(r,2),x=full.rows[idx],y=abl.rows[idx++];stats.total++;abStats.total++;cc((c.id||null)===x.id&&x.id===y.id&&x.R===rr&&y.R===rr&&x.rs===c.rs&&x.pol===(c.pol??null),"order");if(cover)check(cover,x.cover,"cover");
if(cover&&cmp(r,cover)>0n){cc(x.empty&&y.empty,"empty");stats.empty++;abStats.empty++;enh.empty++;continue}cc(!x.empty&&!y.empty,"eligible");let G=[q(1),D(a,r),D(q(4),r2),...tangent.map(t=>D(S(D(a2,r2),M(q(3),t.b)),A(t.alpha,M(q(3),t.b))))].reduce(min);G=up(G);check(G,x.geometry,"geometry");check(G,y.geometry,"geometry");
function evalBad(p,which,area){let q0=S(q(1),p),d,z=null;if(which==="direct"){let pool=curves.filter(z=>cmp(z.b,r)<0n);for(let c of pool){let v=A(c.H,M(q0,c.ib));if(!d||cmp(v,d)<0n){d=v;z=c}}}else{let root=q(isqrt(p[0]*dd*dd/p[1]),dd),lo=[D(pow(p,2),a),D(M(p,root),q(2)),cover?D(p,cover):q(0)].reduce(max);d=S(I.I,lo)}
if(d[0]<=0n)return {bad:cmp(p,q(1))<0n||cmp(r,a)>0n,mode:"inverse",z};
let m2=D(pow(q0,2),d),m3=D(pow(q0,3),pow(d,2));
if(cmp(A(M(p,r),m2),a)>0n)return{bad:true,mode:"mean",z};if(cmp(A(M(p,r2),m3),q(4))>0n)return{bad:true,mode:"disk",z};
if(area)for(let t of [...tangent,{k:"inf",alpha:F0,b:q(0)}]){let far=M(r2,A(M(A(t.alpha,M(q(3),t.b)),p),M(q(3),t.b)));if(cmp(A(far,M(F0,m3)),a2)>0n)return{bad:true,mode:"area-"+t.k,z}}return{bad:false,z};}
for(let [v,ar,st] of [[x,true,stats],[y,false,abStats]]){for(let k of ["harmonic","direct"]){cc(!evalBad(q(0),k,ar).bad&&evalBad(q(1),k,ar).bad,"endpoints");let [l,u]=v[k+"Bracket"].map(P);cc(eq(S(u,l),q(1,dd)),"dyadic");cc(!evalBad(l,k,ar).bad&&evalBad(u,k,ar).bad,"bracket "+k);check(up(u),v[k],"upper");if(k==="direct"){let z=evalBad(u,k,ar);cc(z.z.shape===v.directVia.shape&&eq(z.z.b,P(v.directVia.b))&&eq(z.z.lambda,P(v.directVia.lambda))&&eq(z.z.H,P(v.directVia.H))&&z.mode===v.directVia.mode,"winning witness")}}
cc(I.shape===v.harmonicBest.shape&&eq(I.b,P(v.harmonicBest.b))&&eq(I.I,P(v.harmonicBest.inverse)),"harmonic");let b=min(G,P(v.harmonic)),u=min(b,P(v.direct)),gain=S(b,u);check(b,v.baseline,"baseline");check(u,v.bound,"bound");check(gain,v.gain,"gain");let strict=gain[0]>0n,material=cmp(gain,q(1,100))>=0n;cc(strict===v.strict&&material===v.material,"flags");if(strict){st.strict++;if(v.id)st.finiteStrict++;else st.TDLStrict++;}if(material)st.material++}
let cmpv=cmp(P(x.bound),P(y.bound));if(cmpv<0n)enh.strict++;else if(cmpv===0n)enh.equal++;else enh.worse++;
}}
cc(idx===320&&JSON.stringify(stats)===JSON.stringify(full.counts)&&JSON.stringify(abStats)===JSON.stringify(abl.counts),"counts");return {stats,abStats,enh,anchors:cfg.length,tangents:tangent.map(x=>({k:x.k,a:str(x.alpha),b:str(x.b)}))};
}
// Call alternative(prior momentum, hinge cert, Voronoi rows, replay selection, source reads, full rows, ablation rows).
