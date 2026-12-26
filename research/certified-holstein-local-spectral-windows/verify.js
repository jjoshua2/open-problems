function verify(source,anchors,cold,prior,abel){
function gcd(a,b){a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a||1n}
function Q(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error("zero");let g=gcd(a,b);return[a/g,b/g]}
function p(s){s=String(s);if(s.includes('/'))return Q(...s.split('/'));if(s.includes('.')){let neg=s[0]==='-';s=s.replace('-','');let[a,b]=s.split('.');return Q((neg?-1n:1n)*BigInt(a+b),10n**BigInt(b.length))}return Q(s)}
const add=(a,b)=>Q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),sub=(a,b)=>add(a,Q(-b[0],b[1])),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],min=(a,b)=>cmp(a,b)<=0n?a:b,max=(a,b)=>cmp(a,b)>=0n?a:b,fmt=x=>x[1]===1n?String(x[0]):x.join('/');
const D=10n**36n,E=10n**12n,Z=Q(0),O=Q(1);function fl(a,d=D){let n=a[0]*d,b=a[1];return Q(n>=0n?n/b:-((-n+b-1n)/b),d)}const ce=(a,d=D)=>Q(-fl(Q(-a[0],a[1]),d)[0],fl(Q(-a[0],a[1]),d)[1]);
function isqrt(n){if(n<0n)throw Error("sqrt");if(!n)return 0n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let b=(a+n/a)/2n;if(b>=a)return a;a=b}}
const sqrtup=x=>Q(isqrt(x[0]*D*D/x[1])+1n,D);
function assert(x,m){if(!x)throw Error(m)}
function atan(a,n){let s=Z;for(let j=0;j<n;j++)s=add(s,Q(j%2?-1:1,BigInt(2*j+1)*BigInt(a)**BigInt(2*j+1)));return s}
let pil=sub(mul(Q(16),atan(5,30)),mul(Q(4),atan(239,13))),pih=sub(mul(Q(16),atan(5,31)),mul(Q(4),atan(239,12)));
const PIlo=p("3.141592653589793238462"),PIhi=p("3.141592653589793238463");assert(cmp(PIlo,pil)<0n&&cmp(pih,PIhi)<0n,"pi");
let ln4=p("1.386295");let ex=O,z=O;for(let j=1;j<=20;j++){z=div(mul(z,ln4),Q(j));ex=add(ex,z)}assert(cmp(ex,Q(4))>0n,"log4 upper");
function expminus(x){let n=0;while(cmp(x,O)>0n){x=div(x,Q(2));n++}let s=O,t=O,l,h;for(let j=1;j<=42;j++){t=mul(t,div(x,Q(j)));s=j%2?sub(s,t):add(s,t);if(j===41)l=fl(s);if(j===42)h=ce(s)}for(let j=0;j<n;j++){l=fl(mul(l,l));h=ce(mul(h,h))}return[l,h]}

const O30=10n**30n;const fl30=x=>fl(x,O30),ce30=x=>ce(x,O30),square=x=>pow(x,2);
function cuberootup(x){assert(cmp(x,Z)>=0n,"cube root");let d=10n**18n,N=(x[0]*d*d*d+x[1]-1n)/x[1],lo=0n,hi=1n;while(hi**3n<N)hi*=2n;while(hi-lo>1n){let m=(hi+lo)/2n;if(m**3n>=N)hi=m;else lo=m}return Q(hi,d)}
function sqrtlo(x){return Q(isqrt(x[0]*D*D/x[1]),D)}
function bound(m,k,M,T,kU){
let w=p(m.w),g=p(m.g),n=p(m.n),mm=square(w),gs=square(g),F=mul(Q(2),k),FU=mul(Q(2),kU),factor=mul(Q(2),mul(w,gs)),v=mul(factor,F),vu=mul(factor,FU),B=mul(factor,M);
assert(cmp(v,Z)>0n&&cmp(B,Z)>0n&&cmp(vu,v)>=0n,"positive moment bounds");
let R=fl30(div(square(v),add(B,mul(mm,v)))),delta=fl30(div(R,Q(2)));assert(cmp(delta,Z)>0n&&cmp(R,mm)<=0n,"detuning");let pminus=fl30(div(sub(R,delta),sub(mm,delta))),pplus=fl30(div(square(sub(R,delta)),vu));assert(cmp(pminus,Z)>0n&&cmp(pplus,Z)>0n,"strict sides");
let qh=expminus(div(w,T))[1],X=ce(add(add(O,div(mul(Q(2),qh),sub(O,qh))),div(mul(Q(4),mul(gs,mul(n,sub(Q(2),n)))),mm)));
let fsoftlo=fl30(div(mul(w,pminus),mul(Q(2),X))),psoft=fl30(sub(pminus,div(mul(fsoftlo,X),w))),Dmax=cuberootup(div(mul(Q(2),B),pplus)),phardseparated=fl30(sub(pplus,div(B,pow(Dmax,3))));assert(cmp(square(fsoftlo),sub(mm,delta))<0n&&cmp(Dmax,delta)>0n,"nonempty bands");assert(cmp(psoft,Z)>0n&&cmp(phardseparated,Z)>0n,"band fractions");
let hard=fl30(div(pow(max(Z,sub(v,square(mm))),3),square(B))),off=fl30(div(pow(max(Z,sub(v,div(square(mm),Q(4)))),3),square(add(B,mul(mm,vu)))));let nearD=div(mm,Q(10)),anti=ce30(min(O,div(square(nearD),mul(factor,F))));assert(cmp(anti,O)<0n,"antires near bound");
let chargeSoft=fl30(div(mul(square(delta),psoft),mul(factor,FU))),chargeHigh=fl30(div(mul(square(delta),phardseparated),mul(factor,FU)));
return {T:fmt(T),F_y_L:fmt(F),F_y_U:fmt(FU),M3_y_U:fmt(M),X2_U:fmt(X),m:fmt(mm),variance_Z_L:fmt(fl30(v)),variance_Z_U:fmt(ce30(vu)),E_Z_D2_U:fmt(ce30(B)),one_sided_mean_deviation_L:fmt(R),detuning_Z:fmt(delta),soft_Z_interval:[fmt(square(fsoftlo)),fmt(sub(mm,delta))],soft_frequency_interval_outward:[fmt(fsoftlo),fmt(ce(sqrtup(sub(mm,delta)),E))],soft_weight_L:fmt(psoft),super_Z_interval:[fmt(add(mm,delta)),fmt(add(mm,Dmax))],super_frequency_interval_outward:[fmt(fl(sqrtlo(add(mm,delta)),E)),fmt(ce(sqrtup(add(mm,Dmax)),E))],super_weight_L:fmt(phardseparated),soft_untruncated_L:fmt(pminus),super_untruncated_L:fmt(pplus),hard_Z_ge_2m_L:fmt(hard),hard_strict:cmp(hard,Z)>0n,off_Z_absdiff_ge_m_half_L:fmt(off),near_Z_absdiff_le_m_tenth_charge_fraction_U:fmt(anti),soft_charge_fraction_L:fmt(chargeSoft),super_charge_fraction_L:fmt(chargeHigh)}
}
assert(cmp(PIlo,p("3.14159"))>0n&&cmp(div(Q(16),square(PIlo)),p("1.622"))<0n&&cmp(div(Q(4),PIlo),p("1.28"))<0n,"Pauli caps");let uniform=[],named=[];
for(let m of anchors){let src=source.filter(x=>x.id===m.id);assert(src.length===2&&src.every(x=>x.sha===m.sha&&x.boundary==="TDL"&&cmp(p(x.params.n),p(m.n))===0n&&cmp(p(x.params.g),p(m.g))===0n&&cmp(p(x.params.w),p(m.w))===0n&&cmp(p(x.params.U||0),p(m.U))===0n&&x.lattice===(m.z===4?"square":"chain")),"source");let a=cold.find(x=>x.id===m.id);assert(a&&a.upper===m.upper&&a.rows[0].lo==="0"&&cmp(p(a.rows[0].hi),Q(1,25))===0n,"cold anchor");let ku=p(m.z===4?"1.622":"1.28");uniform.push({id:m.id,T_over_w_uniform_upper:"1/25",...bound(m,p(a.rows[0].kL),p(a.rows[0].M3U),p(a.rows[0].Thi),ku)});
for(let t of m.z===4?["1/4","1/2"]:m.U==="1/5"?["1/4"]:[]){let r=abel.rows.find(x=>x.id===m.id&&cmp(p(x.T),p(t))===0n),old=prior.find(x=>x.id===m.id&&cmp(p(x.T),p(t))===0n);assert(r&&old&&cmp(p(r.kL),p(old.kL))>=0n,"named anchor");named.push({id:m.id,...bound(m,p(r.kL),p(r.M3U),p(t),min(ku,p(old.kU)))})}}
function moments(values){let E=Q(0),v=Q(0),B=Q(0),pMinus=Q(0),pPlus=Q(0);for(let [z,w] of values){z=p(z);w=p(w);E=add(E,mul(z,w));let d=sub(z,O);v=add(v,mul(square(d),w));B=add(B,mul(mul(z,square(d)),w));if(cmp(d,Z)<0n)pMinus=add(pMinus,w);if(cmp(d,Z)>0n)pPlus=add(pPlus,w)}return {mean:fmt(E),variance:fmt(v),B:fmt(B),pMinus:fmt(pMinus),pPlus:fmt(pPlus)}}
let narrow=[];for(let a of [10,1000]){let d=Q(1,2),pminus=div(O,mul(d,add(d,Q(a)))),pplus=div(O,mul(Q(a),add(d,Q(a)))),c=moments([["1/2",fmt(pminus)],[String(a+1),fmt(pplus)],["1",fmt(sub(sub(O,pminus),pplus))]]);assert(c.mean==="1"&&c.variance==="1","fixed var control");narrow.push({a,...c})}
const free=moments([["1","1"]]),two=moments([["1/2","4/5"],["3","1/5"]]);assert(free.variance==="0"&&free.pMinus==="0"&&free.pPlus==="0"&&two.mean==="1"&&two.variance==="1","controls");return{uniform,named,controls:{uncoupled_or_atomic_or_q0:free,variance_only_far_tail:narrow,two_point:two}}}
if(typeof require!=="undefined"&&require.main===module){const fs=require("fs");let a=process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,"utf8")));console.log(JSON.stringify(verify(a[0],a[1],a.slice(4),a[2],a[3]),null,2))}
