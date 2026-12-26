function audit(anchors,cold,prior,abel,saved,src,ledger){
const gcd=(a,b)=>{a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a||1n},Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let d=gcd(a,b);return[a/d,b/d]},p=s=>{s=String(s);if(s.includes('/'))return Q(...s.split('/'));if(s.includes('.')){let f=s.startsWith('-')?-1n:1n;s=s.replace('-','');let[a,b]=s.split('.');return Q(f*BigInt((a||'0')+b),10n**BigInt(b.length))}return Q(s)},add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n)),min=(a,b)=>cmp(a,b)<=0n?a:b,max=(a,b)=>cmp(a,b)>=0n?a:b,eq=(a,b)=>cmp(a,b)===0n,fmt=a=>a.join('/'),Z=Q(0),O=Q(1),G=10n**60n,assert=(x,m)=>{if(!x)throw Error(m||'assert')};
function fl(a,d=G){let n=a[0]*d,b=a[1];return Q(n>=0n?n/b:-((-n+b-1n)/b),d)}const ce=(a,d=G)=>neg(fl(neg(a),d));
function atan(q,n=55){let t=Z;for(let k=0;k<n;k++)t=add(t,Q(k%2?-1:1,BigInt(2*k+1)*BigInt(q)**BigInt(2*k+1)));return[sub(t,Q(1,BigInt(2*n+1)*BigInt(q)**BigInt(2*n+1))),t]}
let a=atan(5),b=atan(239),pi=sub(mul(Q(16),a[0]),mul(Q(4),b[1]));assert(cmp(div(Q(16),pow(pi,2)),p('1.622'))<0n&&cmp(div(Q(4),pi),p('1.28'))<0n);
// Positive Taylor e^(x/m) with geometric tail, invert downward and multiply upper.
function expNeg(x){let n=Number((x[0]+x[1]-1n)/x[1]);n=Math.max(n,1);let y=div(x,Q(n)),t=O,s=O;for(let j=1;j<=70;j++){t=div(mul(t,y),Q(j));s=add(s,t)}let h=add(s,mul(div(mul(t,y),Q(71)),Q(72,71))),l=fl(div(O,h)),u=ce(div(O,s)),lo=O,hi=O;for(let j=0;j<n;j++){lo=fl(mul(lo,l));hi=ce(mul(hi,u))}return[lo,hi]}
let out=[];
for(let m of anchors){let sr=src.filter(x=>x.id===m.id);assert(sr.length===2&&sr.every(x=>x.expected===x.actual&&x.actual===m.sha));let obj=JSON.parse(sr[0].raw);assert(obj.instance_id===m.id&&obj.boundary==='TDL'&&obj.n_sites==='inf'&&obj.lattice===(m.z===4?'square':'chain')&&eq(p(obj.params.n),p(m.n))&&eq(p(obj.params.g),p(m.g))&&eq(p(obj.params.w),p(m.w))&&eq(p(obj.params.U||0),p(m.U)));let ln=ledger.lines.find(s=>s.startsWith('| '+m.id+' |'));assert(eq(p(ln.split('|')[3].trim().split(' = ')[0]),p(m.upper)));
let c=cold.find(x=>x.id===m.id);assert(c.upper===m.upper&&eq(p(c.rows[0].hi),Q(1,25))&&eq(p(c.rows[0].Thi),div(p(m.w),Q(25))));
let jobs=[{r:saved.uniform.find(x=>x.id===m.id),T:p(c.rows[0].Thi),k:p(c.rows[0].kL),M:p(c.rows[0].M3U),ku:p(m.z===4?'1.622':'1.28'),uniform:true}];
for(let r of saved.named.filter(x=>x.id===m.id)){let z=abel.rows.find(x=>x.id===m.id&&eq(p(x.T),p(r.T))),o=prior.find(x=>x.id===m.id&&eq(p(x.T),p(r.T)));assert(z&&o);jobs.push({r,T:p(r.T),k:p(z.kL),M:p(z.M3U),ku:min(p(m.z===4?'1.622':'1.28'),p(o.kU)),uniform:false})}
for(let {r,T,k,M,ku,uniform}of jobs){
let w=p(m.w),g=p(m.g),n=p(m.n),mm=pow(w,2),fac=mul(Q(2),mul(w,pow(g,2))),F=mul(Q(2),k),FU=mul(Q(2),ku),v=mul(fac,F),vu=mul(fac,FU),B=mul(fac,M);
assert(eq(F,p(r.F_y_L))&&eq(FU,p(r.F_y_U))&&eq(M,p(r.M3_y_U))&&eq(mm,p(r.m))&&cmp(v,p(r.variance_Z_L))>=0n&&cmp(vu,p(r.variance_Z_U))<=0n&&cmp(B,p(r.E_Z_D2_U))<=0n);
let R=p(r.one_sided_mean_deviation_L),d=p(r.detuning_Z),pm=p(r.soft_untruncated_L),pp=p(r.super_untruncated_L);assert(cmp(R,Z)>0n&&cmp(mul(R,add(B,mul(mm,v))),pow(v,2))<=0n&&cmp(d,Z)>0n&&cmp(mul(Q(2),d),R)<=0n&&cmp(d,mm)<0n);
assert(cmp(mul(pm,sub(mm,d)),sub(R,d))<=0n&&cmp(mul(pp,vu),pow(sub(R,d),2))<=0n);
let q=expNeg(div(w,T))[1],X=add(div(add(O,q),sub(O,q)),div(mul(Q(4),mul(pow(g,2),mul(n,sub(Q(2),n)))),mm)),Xsaved=p(r.X2_U);assert(cmp(X,Xsaved)<=0n,'different exp outward');
let lo=p(r.soft_frequency_interval_outward[0]),hi=p(r.soft_frequency_interval_outward[1]),zlo=p(r.soft_Z_interval[0]),zhi=p(r.soft_Z_interval[1]),hs=p(r.soft_weight_L);assert(cmp(lo,Z)>0n&&eq(pow(lo,2),zlo)&&eq(zhi,sub(mm,d))&&cmp(pow(hi,2),zhi)>=0n&&cmp(zlo,zhi)<0n&&cmp(hi,w)<0n&&cmp(add(hs,div(mul(lo,Xsaved),w)),pm)<=0n&&cmp(hs,Z)>0n);
let zlow=p(r.super_Z_interval[0]),zup=p(r.super_Z_interval[1]),hl=p(r.super_frequency_interval_outward[0]),hu=p(r.super_frequency_interval_outward[1]),D=sub(zup,mm),ps=p(r.super_weight_L);assert(eq(zlow,add(mm,d))&&cmp(pow(hl,2),zlow)<=0n&&cmp(pow(hu,2),zup)>=0n&&cmp(hl,w)>0n&&cmp(D,d)>0n&&cmp(add(ps,div(B,pow(D,3))),pp)<=0n&&cmp(ps,Z)>0n);
let hard=div(pow(max(Z,sub(v,pow(mm,2))),3),pow(B,2)),off=div(pow(max(Z,sub(v,div(pow(mm,2),Q(4)))),3),pow(add(B,mul(mm,vu)),2)),anti=min(O,div(pow(div(mm,Q(10)),2),mul(fac,F)));
assert(cmp(hard,p(r.hard_Z_ge_2m_L))>=0n&&cmp(off,p(r.off_Z_absdiff_ge_m_half_L))>=0n&&cmp(anti,p(r.near_Z_absdiff_le_m_tenth_charge_fraction_U))<=0n&&cmp(p(r.near_Z_absdiff_le_m_tenth_charge_fraction_U),O)<0n&&r.hard_strict===(cmp(p(r.hard_Z_ge_2m_L),Z)>0n));
assert(cmp(div(mul(pow(d,2),hs),mul(fac,FU)),p(r.soft_charge_fraction_L))>=0n&&cmp(div(mul(pow(d,2),ps),mul(fac,FU)),p(r.super_charge_fraction_L))>=0n);
out.push({id:r.id,T:r.T,uniform,independentX:fmt(X),R:fmt(div(pow(v,2),add(B,mul(mm,v)))),soft:fmt(hs),super:fmt(ps),hard:fmt(hard),off:fmt(off),anti:fmt(anti),hardStrict:r.hard_strict,softCharge:r.soft_charge_fraction_L,superCharge:r.super_charge_fraction_L});
}}
assert(out.length===9&&out.filter(x=>x.hardStrict).length===7);
let ctr=[];for(let A of [10,1000]){let a=Q(A),b=Q(1,2),pm=div(O,mul(b,add(a,b))),pp=div(O,mul(a,add(a,b))),zero=sub(sub(O,pm),pp);assert(cmp(zero,Z)>=0n&&eq(mul(pm,b),mul(pp,a))&&eq(add(mul(pm,pow(b,2)),mul(pp,pow(a,2))),O));let B=add(mul(mul(pm,pow(b,2)),sub(O,b)),mul(mul(pp,pow(a,2)),add(O,a)));ctr.push({A,pm:fmt(pm),pp:fmt(pp),B:fmt(B)})}
assert(eq(add(mul(Q(4,5),Q(1,2)),mul(Q(1,5),Q(3))),O)&&eq(add(mul(Q(4,5),Q(1,4)),mul(Q(1,5),Q(4))),O)&&eq(add(mul(Q(4,5),Q(1,8)),mul(Q(1,5),Q(12))),Q(5,2)));
return{rows:out,controls:ctr,hardStrict:7,hardNonwins:2};
}
if(typeof require!=='undefined'&&require.main===module){const fs=require('fs');console.log(JSON.stringify(audit(...process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')))),null,2))}
