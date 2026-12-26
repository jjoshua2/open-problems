function audit(G,entropy,prior,saved,source){
const gcd=(a,b)=>{a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a||1n},Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let d=gcd(a,b);return[a/d,b/d]},p=s=>{s=String(s);if(s.includes('/'))return Q(...s.split('/'));if(s.includes('.')){let f=s.startsWith('-')?-1n:1n;s=s.replace('-','');let[a,b]=s.split('.');return Q(f*BigInt((a||'0')+b),10n**BigInt(b.length))}return Q(s)},add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],min=(a,b)=>cmp(a,b)<=0n?a:b,max=(a,b)=>cmp(a,b)>=0n?a:b,eq=(a,b)=>cmp(a,b)===0n,fmt=a=>a.join('/'),Z=Q(0),O=Q(1),D=10n**50n,assert=(x,m)=>{if(!x)throw Error(m||'assert')};
function fl(a,d=D){let n=a[0]*d,b=a[1];return Q(n>=0n?n/b:-((-n+b-1n)/b),d)}const ce=(a,d=D)=>neg(fl(neg(a),d));
function ln12(x){let t=div(sub(x,O),add(x,O)),t2=pow(t,2),l=fl(t),h=ce(t),lo=Z,hi=Z;for(let i=0;i<70;i++){lo=add(lo,fl(div(mul(Q(2),l),Q(2*i+1))));hi=add(hi,ce(div(mul(Q(2),h),Q(2*i+1))));l=fl(mul(l,t2));h=ce(mul(h,t2))}return[lo,add(hi,ce(div(mul(Q(2),h),mul(Q(141),sub(O,t2)))))]}
let ln2=ln12(Q(2));assert(cmp(ln2[1],Q(7,10))<0n);function ln(x){let inv=cmp(x,O)<0n;if(inv)x=div(O,x);let k=0;while(cmp(x,Q(2))>0n){x=div(x,Q(2));k++}let a=ln12(x),l=add(a[0],mul(Q(k),ln2[0])),h=add(a[1],mul(Q(k),ln2[1]));return inv?[neg(h),neg(l)]:[l,h]}
const A=(a,b)=>[add(a[0],b[0]),add(a[1],b[1])],S=(a,b)=>[sub(a[0],b[1]),sub(a[1],b[0])],M=(a,b)=>cmp(b,Z)>=0n?a.map(x=>mul(x,b)):[mul(a[1],b),mul(a[0],b)];
// Reconstruct log reference via literal Werner marginals and prior orbit coefficients.
let u=Q(6),v=Q(10),a=M(ln(v),Q(2,3)),d=S(ln(u),M(ln(v),Q(1,3))),c=S(S(ln(Q(36)),M(a,Q(1,2))),M(d,Q(1,4)));
let rap=ln(Q(3,2)),ptap=ln(Q(2,9)),Aap=A(A(c,ptap),M(rap,Q(1,4))),h=S(d,rap),rside=ln(Q(3*(6+3*10),3*6+10+8)),ptside=ln(Q(3*6+10+8,12*(6+10+2))),Aend=A(A(c,ptside),M(rside,Q(1,4))),ap=M(ln(Q(3)),Q(2,3)),pathA=S(ln(Q(10,3)),M(ap,Q(1,2))),cs=M(S(A(M(a,Q(3)),ap),rside),Q(1,4)),cd=M(A(h,M(d,Q(2))),Q(1,2)),b=M(cs,Q(5,4)),delta=S(cd,b),aa=A(M(A(A(Aap,pathA),M(Aend,Q(2))),Q(1,4)),M(delta,Q(1,8)));
let As=p(entropy.A),bs=p(entropy.b);assert(cmp(delta[0],Z)>0n&&cmp(b[0],bs)>=0n&&cmp(As,add(aa[1],mul(sub(b[1],bs),Q(21,40))))>=0n,'all-state rounded entropy');
assert(cmp(As,add(p(entropy.Ainterval[1]),mul(sub(p(entropy.binterval[1]),bs),Q(21,40))))>=0n,'full author rounding slack');
assert(source.pin===source.live&&source.pin==='6dc875bb3d279a01321a5e9286b4d948d1b23cf8');
// Exact true dimer cover from partner map, derive occupied squares by checking literal diagonal.
let geometry=[];for(let L of [4,6,8,12,16,24]){let N=L*L,k=(x,y)=>((x%L+L)%L)+L*((y%L+L)%L),key=(a,b)=>[a,b].sort((a,b)=>a-b).join(','),Dimer=new Set,side=new Set,cover=new Map,inc=Array.from({length:N},()=>[]),tiles=[];
for(let y=0;y<L;y++)for(let x=0;x<L;x++){let a=k(x,y);Dimer.add(key(a,k(x+(y%2?-1:1),y+(x%2?-1:1))));side.add(key(a,k(x+1,y)));side.add(key(a,k(x,y+1)));}
for(let y=0;y<L;y++)for(let x=0;x<L;x++){let s=[k(x,y),k(x+1,y),k(x,y+1),k(x+1,y+1)],diag=[key(s[0],s[3]),key(s[1],s[2])].filter(e=>Dimer.has(e));assert(diag.length<=1);if(!diag.length)continue;let d=diag[0].split(',').map(Number),o=s.filter(a=>!d.includes(a)),ori=d.includes(s[0])?0:1,i=tiles.length;tiles.push({d,o,ori,s});for(let u of s)inc[u].push(i);for(let e of [diag[0],...d.flatMap(u=>o.map(v=>key(u,v)))])cover.set(e,(cover.get(e)||0)+1)}
assert(tiles.length===N/2&&Dimer.size===N/2&&side.size===2*N&&cover.size===5*N/2&&[...cover].every(([e,n])=>n===1&&(side.has(e)||Dimer.has(e))));assert(inc.every((a,i)=>a.length===2&&tiles[a[0]].d.includes(i)!==tiles[a[1]].d.includes(i)&&tiles[a[0]].ori!==tiles[a[1]].ori&&new Set([...tiles[a[0]].s,...tiles[a[1]].s]).size===7));geometry.push({L,N,tiles:tiles.length,edges:cover.size})}
// Full 16-spin basis of four local spins, explicit CG singlet projector and exact rational PSD residual.
const mats=Array.from({length:16},()=>Array(16).fill(0)),clone=()=>mats.map(r=>r.slice()),H=clone(),D2=clone(),P12=clone(),vec=Array(16).fill(0);for(let x=0;x<16;x++){let a=(x&1)+(x>>1&1),b=(x>>2&1)+(x>>3&1);if(a+b===2)vec[x]=a===1?-1:2}
for(let x=0;x<16;x++){let diff=(x^(x>>1))&1;D2[x][x]=diff?1:2;if(diff)D2[x^3][x]=1;for(let [u,v,w]of [[0,1,5],[0,2,4],[0,3,4],[1,2,4],[1,3,4]]){let z=(x>>u^x>>v)&1;H[x][x]+=z?-w:w;if(z)H[x^(1<<u)^(1<<v)][x]+=2*w}for(let y=0;y<16;y++)P12[x][y]=vec[x]*vec[y]}
let R=H.map((r,i)=>r.map((x,j)=>12*x+(i===j?180:0)-24*D2[i][j]+16*P12[i][j])).map(r=>r.map(x=>Q(x))),pivots=[];for(let i=0;i<16;i++){let v=R[i][i];assert(cmp(v,Z)>=0n);if(!v[0]){assert(R[i].slice(i+1).every(x=>!x[0]));continue}pivots.push(fmt(v));for(let j=i+1;j<16;j++)for(let k=j;k<16;k++){let z=sub(R[j][k],div(mul(R[i][j],R[i][k]),v));R[j][k]=R[k][j]=z}}
assert(pivots.length===8); // j_d1,j_o0 rank3 and F2 rank5
function expNeg(x){let n=Math.max(1,Number((x[0]+x[1]-1n)/x[1])),y=div(x,Q(n)),t=O,s=O;assert(n<10000);for(let j=1;j<=60;j++){t=div(mul(t,y),Q(j));s=add(s,t)}let up=add(s,mul(div(mul(t,y),Q(61)),Q(62,61))),l=fl(div(O,up)),h=ce(div(O,s)),lo=O,hi=O;for(let i=0;i<n;i++){lo=fl(mul(lo,l));hi=ce(mul(hi,h))}return[lo,hi]}
let U=p('-.432631487'),g=Q(4,5),L=p('-.4584783'),oldU=p('-.430736149'),aC=p('.65227935');
function xBounds(T,a,q,U0){if(!T[0]){let x=div(add(U0,Q(3,8)),sub(g,q));return[x,x,Z,Z]}
let z=expNeg(div(sub(O,div(q,a)),T)),u0=mul(Q(3),z[0]),u1=mul(Q(3),z[1]),Nlo=add(add(U0,Q(3,8)),mul(div(T,Q(2)),ln(add(O,u0))[0])),Nhi=add(add(U0,Q(3,8)),mul(div(T,Q(2)),ln(add(O,u1))[1])),dl=div(u0,mul(Q(2),mul(a,add(O,u0)))),dh=div(u1,mul(Q(2),mul(a,add(O,u1))));
return[div(Nlo,sub(g,q)),div(Nhi,sub(g,q)),dl,dh]}
let rows=[],oldTs=['.005','.01','.02','.03','.04','.05','.06','.08','.1','.14'].map(p),oldqs=['.648','.644','.632','.619','.604','.587','.569','.529','.485','.39'].map(p);
for(let [i,r]of G.entries()){let T=p(r.T),s=saved[i],eDim=min(Q(21,40),add(U,mul(Q(7,10),T))),e=eDim;if(cmp(mul(T,bs),O)<0n)e=min(e,div(add(U,mul(T,As)),sub(O,mul(T,bs))));assert(eq(ce(e,10n**12n),p(s.energySupportUpper))&&eq(eDim,p(s.energyDimensionUpper)));
let pr=prior.find(x=>eq(p(x[0]),T)),pRef=pr?p(pr[4]):!T[0]?Q(57631487,300000000):Z;assert(eq(pRef,p(s.oldP)));
let ogeo=p('.486812'),o=min(ogeo,div(add(mul(Q(4),e),p('4.350229')),p('5.8'))),oDim=min(ogeo,div(add(mul(Q(4),eDim),p('4.350229')),p('5.8')));assert(eq(ce(o,10n**12n),p(s.staggeredSupportAbsUpper))&&eq(ce(pow(o,2),10n**12n),p(s.staggeredSquareUpper))&&eq(oDim,p(s.staggeredDimensionSupport))&&s.staggeredStrict===(cmp(o,ogeo)<0n)&&s.staggeredEntropyRescue===(cmp(o,ogeo)<0n&&cmp(oDim,ogeo)>=0n));
let modes={};for(let mode of ['unconditional','conditional']){let a=p(r[mode].a),q=p(r[mode].q),rr=s.modes[mode],x=p(rr.sideUpper),[xl,xh,dl,dh]=xBounds(T,a,q,U);assert(eq(a,p(rr.plateau))&&eq(q,p(rr.q))&&cmp(x,xh)>=0n&&cmp(q,a)<=0n&&cmp(q,Z)>=0n);
let r0=max(Z,mul(mul(Q(-2),a),x)),tau=div(a,g),re=max(r0,max(add(Q(3,4),mul(Q(2),sub(e,mul(g,x)))),add(Q(3,4),mul(Q(2),div(sub(Q(-3,8),mul(tau,e)),sub(O,tau))))));
let pj=max(Z,div(sub(sub(mul(Q(1,10),re),e),Q(3,8)),Q(2,5))),pf=max(pRef,pj);assert(eq(fl(r0,10n**12n),p(rr.tripletSupportLower))&&eq(fl(pj,10n**12n),p(rr.pJointLower))&&eq(fl(pf,10n**12n),p(rr.pSupportLower))&&rr.pGain===(cmp(pj,pRef)>0n)&&rr.rStrict===(cmp(r0,Z)>0n));
modes[mode]={r:fmt(r0),p:fmt(pf),strict:rr.rStrict,pGain:rr.pGain};
if(mode==='conditional'&&oldTs.some(t=>eq(t,T))){let j=oldTs.findIndex(t=>eq(t,T)),oldq=oldqs[j],[oxl,oxh]=xBounds(T,a,oldq,oldU),historical=p(s.oldConditionalR);assert(cmp(historical,max(Z,add(Q(3,4),mul(Q(2),sub(L,mul(g,oxh))))))<=0n&&cmp(r0,historical)>0n);
 // Global stronger comparator at same CURRENT U for every q' via convex tangent lower to pressure numerator, anchored chosen q.
 let Nlo=mul(xl,sub(g,q)),x0=div(sub(Nlo,mul(dh,q)),g),xa=div(add(Nlo,mul(dl,sub(a,q))),sub(g,a)),xMin=min(xl,min(x0,xa)),oldMax=max(Z,add(Q(3,4),mul(Q(2),sub(L,mul(g,xMin)))));
 modes[mode].oldCurrentOptimizedUpper=fmt(oldMax);modes[mode].strictVsOptimizedCurrent=cmp(r0,oldMax)>0n;
}}
rows.push({T:r.T,modes,staggeredStrict:s.staggeredStrict,rescue:s.staggeredEntropyRescue,priorPositive:cmp(pRef,Z)>0n})}
return {entropy:{A:fmt(As),b:fmt(bs),roundedSlack:fmt(sub(As,add(p(entropy.Ainterval[1]),mul(sub(p(entropy.binterval[1]),bs),Q(21,40)))))},geometry,pivots,rows}
}
if(typeof require!=='undefined'&&require.main===module){const fs=require('fs');console.log(JSON.stringify(audit(...process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')))),null,2))}
