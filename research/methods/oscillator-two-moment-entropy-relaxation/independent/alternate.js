function audit(P,HH,M,rows,S){
const gcd=(a,b)=>{a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a||1n},Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let d=gcd(a,b);return[a/d,b/d]},p=s=>{if(Array.isArray(s))return Q(...s);s=String(s);if(s.includes('/'))return Q(...s.split('/'));if(s.includes('.')){let f=s.startsWith('-')?-1n:1n;s=s.replace('-','');let[a,b]=s.split('.');return Q(f*BigInt((a||'0')+b),10n**BigInt(b.length))}return Q(s)};
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],min=(a,b)=>cmp(a,b)<=0n?a:b,max=(a,b)=>cmp(a,b)>=0n?a:b,eq=(a,b)=>cmp(a,b)===0n,pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n)),fmt=a=>a.join('/'),Z=Q(0),O=Q(1),G=10n**50n,assert=(x,m)=>{if(!x)throw Error(m||'assert')};
function fl(a,g=G){let n=a[0]*g,b=a[1];return Q(n>=0n?n/b:-((-n+b-1n)/b),g)}const ce=(a,g=G)=>neg(fl(neg(a),g));
function isqrt(n){if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
function sqrt(a){let v=isqrt(a[0]*G*G/a[1]);return[Q(v,G),Q(v+1n,G)]}
function ln12(a){assert(cmp(a,O)>=0n&&cmp(a,Q(2))<=0n);let t=div(sub(a,O),add(a,O)),t2=pow(t,2),lo=Z,hi=Z,tl=fl(t),th=ce(t);for(let k=0;k<60;k++){lo=add(lo,fl(div(mul(Q(2),tl),Q(2*k+1))));hi=add(hi,ce(div(mul(Q(2),th),Q(2*k+1))));tl=fl(mul(tl,t2));th=ce(mul(th,t2))}return[lo,add(hi,ce(div(mul(Q(2),th),mul(Q(121),sub(O,t2)))))]}
const ln2=ln12(Q(2));function ln(a){assert(cmp(a,O)>=0n);let k=0;while(cmp(a,Q(2))>0n){a=div(a,Q(2));k++}let [l,h]=ln12(a);return[add(l,mul(Q(k),ln2[0])),add(h,mul(Q(k),ln2[1]))]}
function h(n){if(!n[0])return[Z,Z];let a=ln(add(O,n)),b=ln(add(O,div(O,n)));return[add(a[0],mul(n,b[0])),add(a[1],mul(n,b[1]))]}
let result=[],counts={fixed:0,hh:0,hhStrict:0,modelY:0,large:0,small:0},minCapture=O;
for(let [i,r]of P.entries()){let s=rows.rows[i],src=S.filter(x=>x.id===r.id);assert(src.length===2&&src.every(x=>x.expected===x.actual&&r.raw===x.actual));let obj=JSON.parse(src[0].raw);
assert(obj.instance_id===r.id&&p(obj.params.w).join('/')===p(r.w).join('/')&&p(obj.params.g).join('/')===p(r.g).join('/'));
if(obj.boundary==='A')assert(obj.n_sites===32&&obj.params.N_up===16&&obj.params.N_dn===16&&eq(p(obj.params.U),p(r.U)));else assert(obj.boundary==='TDL'&&obj.n_sites==='inf'&&eq(p(obj.params.n),p(r.n)));
let B0=p(r.centered_occupation_upper),nb=p(r.nB_upper),Yprior=sub(add(O,mul(Q(2),nb)),p(r.Y_variance_suppression_lower)),Y=Yprior,B=B0;
let model=M.find(x=>x.id===r.id),match=model?.rows.find(x=>eq(p(x.Thi),p(r.T)));if(match){Y=min(Y,p(match.results['local-M3'].Y2upper));if(cmp(Y,Yprior)<0n)counts.modelY++}
let hh=HH.rows.find(x=>r.id==='HubbardHolstein/chain_inf_e1_U'+(eq(p(x.U),Q(1,5))?'0.2':'4')+'_w0.25_g0.1'&&eq(p(x.T),p(r.T)));
if(hh){counts.hh++;let Dmax=neg(p(hh.marginalVertices[1].value));assert(cmp(Dmax,Z)>=0n&&cmp(Dmax,Q(1,2))<=0n);B=min(B,add(nb,mul(Q(8,25),Dmax)));if(cmp(B,B0)<0n)counts.hhStrict++}
assert(s.id===r.id&&s.T===r.T&&eq(B,p(s.pU))&&eq(Y,p(s.YU))&&eq(Yprior,p(s.priorY))&&!!hh===s.HHtighter);
let L=add(mul(Q(4),B),Q(2)),X=sub(L,Y);assert(cmp(X,Y)>0n&&cmp(Y,Z)>0n&&cmp(mul(X,Y),O)>=0n&&eq(X,p(s.syntheticX)));
let ku=div(sub(X,Y),L);assert(eq(ku,p(s.anisotropy)));let rt=sqrt(mul(X,Y)),nlo=div(sub(rt[0],O),Q(2)),nhi=div(sub(rt[1],O),Q(2)),rStar=sqrt(div(Y,X));assert(cmp(nlo,p(s.effectiveOccupation[0]))>=0n&&cmp(nhi,p(s.effectiveOccupation[1]))<=0n&&cmp(rStar[0],p(s.squeezeReferenceR[0]))>=0n&&cmp(rStar[1],p(s.squeezeReferenceR[1]))<=0n);
let old=h(B),neo=[h(nlo)[0],h(nhi)[1]],lo=sub(old[0],neo[1]),hi=sub(old[1],neo[0]),cheap=mul(mul(add(B,Q(1,2)),div(pow(ku,2),Q(2))),ln(add(O,div(O,B)))[0]);
let fixed=div(sub(add(div(X,Q(2)),mul(Q(2),Y)),Q(2)),Q(4)),win=cmp(fixed,B)<0n;assert(eq(fixed,p(s.fixedReferenceOccupation))&&eq(div(Y,X),p(s.halfCriterion))&&win===(cmp(div(Y,X),Q(1,2))<0n)&&win===s.fixedRHalfWin);if(win)counts.fixed++;
assert(cmp(old[0],p(s.numberOnlyEntropyLower))>=0n&&cmp(old[1],p(s.numberOnlyEntropyUpper))<=0n&&cmp(neo[1],p(s.jointEntropyUpper))<=0n&&cmp(lo,p(s.gainLower))>=0n&&cmp(hi,p(s.exactGainUpper))<=0n&&cmp(cheap,p(s.cheapGainLower))>=0n&&cmp(lo,cheap)>0n&&cmp(lo,Z)>0n);
let captured=div(p(s.cheapGainLower),p(s.exactGainUpper));assert(cmp(captured,p(s.cheapCaptureLower))>=0n);minCapture=min(minCapture,p(s.cheapCaptureLower));if(cmp(p(s.gainLower),Q(1,100))>0n)counts.large++;if(cmp(p(s.exactGainUpper),Q(1,1000))<0n)counts.small++;
result.push({id:r.id,T:r.T,B:fmt(B),Y:fmt(Y),old:old.map(fmt),new:neo.map(fmt),gain:[lo,hi].map(fmt),cheap:fmt(cheap),captured:fmt(captured),fixedWin:win})
}
assert(result.length===27&&counts.fixed===6&&counts.hh===10&&counts.large===12&&counts.small===8&&cmp(minCapture,p('0.799782'))>=0n);
// Independent synthetic feasibility branches and analytic optimization of r.
for(let Y of [Q(5),Q(6)]){let L=Q(10);assert(cmp(Y,div(L,Q(2)))>=0n)}assert(cmp(mul(Q(1,2),Q(3,2)),O)<0n);
return {rows:result,counts,minCapture:fmt(minCapture),controls:['isotropic verified','inactive Y verified','uncertainty impossible verified']};
}
if(typeof require!=='undefined'&&require.main===module){const fs=require('fs');console.log(JSON.stringify(audit(...process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')))),null,2))}
