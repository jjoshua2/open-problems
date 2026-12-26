function verify(A,S,ledger){
const gcd=(a,b)=>{a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a||1n};
const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let d=gcd(a,b);return[a/d,b/d]},P=s=>Q(...String(s).split('/')),add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],min=(a,b)=>cmp(a,b)<=0n?a:b,max=(a,b)=>cmp(a,b)>=0n?a:b,fmt=a=>a.join('/'),pow=(a,k)=>Q(a[0]**BigInt(k),a[1]**BigInt(k));
const O=Q(1),Z=Q(0),G=10n**120n,assert=(x,m)=>{if(!x)throw Error(m||'assert')};
function fl(a,d=G){let n=a[0]*d,b=a[1];return Q(n>=0n?n/b:-((-n+b-1n)/b),d)}const ce=(a,d=G)=>neg(fl(neg(a),d)),iv=a=>[a,a],trim=a=>[fl(a[0]),ce(a[1])],ad=(a,b)=>trim([add(a[0],b[0]),add(a[1],b[1])]),su=(a,b)=>trim([sub(a[0],b[1]),sub(a[1],b[0])]);
function ml(a,b){let v=a.flatMap(x=>b.map(y=>mul(x,y)));return trim([v.reduce(min),v.reduce(max)])}
const sc=(a,b)=>ml(a,iv(b)),di=(a,b)=>{assert(cmp(b[0],Z)>0n);return ml(a,[div(O,b[1]),div(O,b[0])])};
function isqrt(n){if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
function rt(a){assert(cmp(a[0],Z)>=0n);let k=x=>isqrt(x[0]*G*G/x[1]);return[Q(k(a[0]),G),Q(k(a[1])+1n,G)]}
function atan(t,N=400){assert(cmp(t,Z)>0n&&cmp(t,O)<0n&&N%2===0);let x=iv(t),s=iv(Z),t2=iv(mul(t,t));for(let k=0;k<N;k++){s=ad(s,sc(x,Q(k%2?-1:1,2*k+1)));x=ml(x,t2)}return [s[0],ce(add(s[1],div(x[1],Q(2*N+1))))]}
const pi=su(sc(atan(Q(1,5),100),Q(16)),sc(atan(Q(1,239),100),Q(4)));
function full(C,g){let m=[iv(div(O,mul(Q(2),g))),sc(rt(di(pi,iv(g))),div(O,mul(Q(4),g)))];for(let n=2;n<C.length;n++)m.push(sc(m[n-2],div(Q(n),mul(Q(2),g))));return C.reduce((s,c,i)=>ad(s,sc(m[i],c)),iv(Z))}
function erfnorm(C,g,t){let g2=mul(g,add(O,mul(t,t))),bcoef=di(iv(t),rt(sc(pi,g))),J=[sc(rt(di(pi,iv(g2))),Q(1,2)),iv(div(O,mul(Q(2),g2)))];for(let n=2;n<C.length;n++)J.push(sc(J[n-2],div(Q(n-1),mul(Q(2),g2))));
let Iminus=di(atan(t),rt(sc(pi,g))),I=[ml(bcoef,J[0])];I.push(ad(sc(Iminus,div(O,mul(Q(2),g))),ml(bcoef,J[1])));for(let n=2;n<C.length;n++)I.push(ad(sc(I[n-2],div(Q(n),mul(Q(2),g))),ml(bcoef,J[n])));return C.reduce((s,c,i)=>ad(s,sc(I[i],c)),iv(Z))}
let rows=[];
for(let r of A.rows){let src=S.find(s=>s.id===r.id),w=P(r.omega),a=Q(r.a),g=div(mul(w,pow(a,2)),Q(2));assert(src.pin===src.live&&src.pin===r.source_sha);let o=JSON.parse(src.raw);assert(o.instance_id===r.id&&o.model==='QDot2D'&&o.boundary==='O'&&o.n_sites===2&&o.params.N_up===1&&o.params.N_dn===1&&src.raw.match(/"omega"\s*:\s*([0-9.]+)/)[1]===r.source&&r.frequency_exact===r.omega&&cmp(P(ledger.lines.find(a=>a.startsWith(r.id+',' )).split(',')[1]),P(r.L))===0n);
let coeff=r.coefficients.map(BigInt),mx=coeff.map(x=>x<0n?-x:x).reduce((a,b)=>a>b?a:b),C=Array(2*coeff.length-1).fill(0n);for(let i=0;i<coeff.length;i++)for(let j=0;j<coeff.length;j++)C[i+j]+=coeff[i]*coeff[j];C=C.map(x=>Q(x,mx*mx));
let N=full(C,g);assert(cmp(N[0],Z)>0n);let E0=sub(P(r.L),w),EU=sub(P(r.U),w),B=P(r.E1);assert(cmp(B,EU)>0n&&cmp(EU,E0)>=0n);let err=rt(iv(div(sub(EU,E0),sub(B,E0))))[1];
for(let q0 of ['5/4','3/2','2','5/2','3','4','5','6','8']){let q=P(q0),t=div(sub(q,O),add(q,O)),free=div(sub(pow(q,2),O),add(pow(q,2),O)),I=di(erfnorm(C,g,t),N),L=max(Z,sub(I[0],err));let prod=di(erfnorm([O],g,t),full([O],g)),ref=di(iv(t),rt(iv(add(O,pow(t,2)))));assert(cmp(prod[0],ref[1])<=0n&&cmp(prod[1],ref[0])>=0n&&cmp(prod[1],free)<0n,'free control');
let radial=sub(O,di(full(C,mul(g,add(O,pow(t,2)))),N)[1]),simple=max(Z,sub(radial,err)),strict=cmp(L,free)>0n,base=cmp(simple,free)>0n;assert(cmp(L,O)<=0n);
rows.push({id:r.id,q:q0,traceError:fmt(ce(err,10n**25n)),balanceLower:fmt(fl(L,10n**12n)),simpleLower:fmt(fl(simple,10n**12n)),freeExact:fmt(free),strict,base,rescue:strict&&!base,gain:fmt(fl(max(Z,sub(L,free)),10n**12n))})
}}
return rows;
}
if(typeof require!=='undefined'&&require.main===module){const fs=require('fs');console.log(JSON.stringify(verify(...process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')))),null,2))}
