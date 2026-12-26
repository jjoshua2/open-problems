function audit(rows,prior){
const Q=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}let a=n<0n?-n:n,b=d;while(b){let c=a%b;a=b;b=c}return[n/a,d/a]},p=s=>{s=String(s);let a=s.split('/');if(a.length===2)return Q(...a);if(!s.includes('.'))return Q(s);const [i,f]=s.split('.');return Q(BigInt(i+f),10n**BigInt(f.length))},add=(a,b)=>Q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),neg=a=>Q(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],max=(a,b)=>cmp(a,b)>0n?a:b,min=(a,b)=>cmp(a,b)<0n?a:b,fmt=x=>x.join('/'),zero=Q(0),one=Q(1),D=10n**50n,assert=(x,m)=>{if(!x)throw Error(m)};
function floor(x){let n=x[0]*D,d=x[1];return Q(n>=0n?n/d:-((-n+d-1n)/d),D)}const ceil=x=>neg(floor(neg(x)));
const cache=new Map();function root(a){const key=fmt(a);if(cache.has(key))return cache.get(key);let n=a[0]*D*D/a[1],l=0n,h=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(h-l>1n){let m=(h+l)>>1n;if(m*m<=n)l=m;else h=m}const v=Q(l,D);cache.set(key,v);return v}
function expUpper(x){let j=0;while(cmp(x,one)>0n){x=div(x,Q(2));j++}let s=one,t=one;for(let i=1;i<=60;i++){t=floor(mul(t,div(x,Q(i))));s=add(s,t)}let v=ceil(div(one,s));while(j--)v=ceil(mul(v,v));return v}
function log12(x){const r=ceil(div(sub(x,one),add(x,one))),rr=ceil(mul(r,r));let t=r,s=zero;for(let i=0;i<50;i++){s=ceil(add(s,div(t,Q(2*i+1))));t=ceil(mul(t,rr))}return ceil(mul(Q(2),add(s,div(t,mul(Q(101),sub(one,rr))))))}
const l2=log12(Q(2));function log(x){let n=0;while(cmp(x,Q(2))>0n){x=div(x,Q(2));n++}return add(log12(x),mul(Q(n),l2))}
let count=0,resc=0,strict=0,positive=0,modeChecks=0,gridMaxChecks=0,out=[];
for(const r of rows.rows){const U=p(r.U),T=p(r.T),ut=p(r.auxU),N=r.N,k=p(r.k_cross_lower),base=p(r.baselineD_upper),op=p(r.optional_priorD_upper),basic=max(zero,sub(neg(ut),mul(T,p('1.386295'))));
let ub=null,f=null,kk=zero;
if(cmp(U,Q(12))>0n){const en=m=>div(sub(mul(U,Q(m*m)),Q(12*m)),mul(Q(2),T));ub=add(one,mul(Q(2),expUpper(en(1))));for(let m=2;m<=16;m++)ub=add(ub,expUpper(en(m)));ub=add(ub,div(expUpper(en(17)),sub(one,expUpper(sub(en(18),en(17))))));assert(cmp(ub,p(r.shifted_atomic_partition_upper))<=0n,'partition');f=neg(mul(T,log(ub)));assert(cmp(f,p(r.F_no_cross_lower))>=0n,'free');kk=max(basic,max(zero,sub(f,ut)));assert(cmp(k,kk)<=0n,'k');assert(cmp(p(r.entropy_only_cross_lower),basic)<=0n,'basic')}
else assert(!k[0]&&!r.shifted_atomic_partition_upper,'U<=12');
assert(cmp(base,div(add(add(Q(4),ut),mul(T,p('1.386295'))),U))>=0n,'baseline d');let candidate=prior.rows.find(x=>x.id===r.id&&cmp(p(x.T),T)>=0n);assert(cmp(op,candidate?min(base,p(candidate.d_upper)):base)===0n,'prior d');
assert(cmp(k,p(r.uniform_hole_F_lower))===0n&&!p(r.uniform_total_number_F)[0],'F');
if(N)assert(cmp(p(r.finite_global_distance_lower),div(k,Q(8)))<=0n,'global');
for(const [d,w,m3,q] of [[base,r.baseline_local,p(r.baseline_M3_upper),p(r.baseline_uniform_hole_QFI_site_lower)],[op,r.optional_local,p(r.optional_M3_upper),p(r.optional_uniform_hole_QFI_site_lower)]]){
const trueM=add(mul(mul(Q(56),U),add(Q(15),mul(Q(18),d))),mul(Q(536),add(Q(24),mul(Q(32),d))));assert(cmp(m3,trueM)>=0n,'M3');if(k[0])assert(cmp(mul(mul(q,q),add(mul(T,T),div(trueM,mul(Q(4),k)))),mul(k,k))<=0n,'QFI');else assert(!q[0],'zero QFI');
if(w.M){const m=w.M,tail=N&&m>=N?zero:div(mul(Q(16),d),mul(Q(m),root(Q(m-1)))),v=max(zero,sub(k,tail)),uproot=x=>add(root(x),Q(1,D)),norm=max(Q(2),uproot(Q(m)));assert(cmp(p(w.trace_distance_lower),div(v,mul(Q(4),norm)))<=0n,'local');assert(cmp(p(w.truncated_bond_mean_lower),div(v,Q(2)))<=0n,'mean');let su=zero;for(let j=2;j<=m;j++)su=add(su,uproot(Q(j)));assert(cmp(p(w.some_number_matrix_element_lower),div(v,mul(Q(8),su)))<=0n,'element');modeChecks++;
for(let j=2;j<=128;j++){let tl=N&&j>=N?zero:div(mul(Q(16),d),mul(Q(j),uproot(Q(j-1)))),upper=div(max(zero,sub(k,tl)),mul(Q(4),max(Q(2),root(Q(j)))));assert(cmp(upper,add(p(w.trace_distance_lower),Q(1,10n**12n)))<=0n,'grid optimum');gridMaxChecks++}}
else assert(!p(w.trace_distance_lower)[0]&&!k[0],'zero local')
}
if(k[0]){positive++;if(!p(r.entropy_only_cross_lower)[0])resc++}if(r.strict_thermal_improvement)strict++;count++;out.push({id:r.id,T:r.T,partition_alt_upper:ub?fmt(ceil(ub)):null,free_alt_lower:f?fmt(floor(f)):null,k_alt_lower:fmt(floor(kk))})
}return{count,positive,resc,strict,modeChecks,gridMaxChecks,rows:out}}

if(typeof require!=='undefined'&&require.main===module){const fs=require('fs');console.log(JSON.stringify(audit(...process.argv.slice(2).map(x=>JSON.parse(fs.readFileSync(x,'utf8')))),null,2))}
