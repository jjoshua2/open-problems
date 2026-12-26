function audit(saved){
const gcd=(a,b)=>{a=a<0n?-a:a;while(b){[a,b]=[b,a%b]}return a||1n};
const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error('zero');if(b<0n){a=-a;b=-b}let d=gcd(a,b);return[a/d,b/d]};
function P(x){if(Array.isArray(x))return Q(...x);let s=String(x),f=s.startsWith('-')?-1n:1n;s=s.replace('-','');if(s.includes('.')){let[a,b]=s.split('.');return Q(f*BigInt(a+b),10n**BigInt(b.length))}return Q(f*BigInt(s))}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>Q(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],min=(a,b)=>cmp(a,b)<=0n?a:b,max=(a,b)=>cmp(a,b)>=0n?a:b,pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n)),sum=(...a)=>a.reduce(add,Q(0)),fmt=a=>a.map(String);
const eq=(a,b)=>!cmp(a,b),asrt=(x,m)=>{if(!x)throw Error(m||'assert')},z=Q(0),one=Q(1),th=Q(23,20),cl=P('.449167402537085'),G=10n**30n;
function fl(x){let n=x[0]*G,d=x[1];return Q(n>=0n?n/d:-((-n+d-1n)/d),G)}const ce=x=>neg(fl(neg(x)));
function atan(q){let s=z;for(let j=0;j<55;j++)s=add(s,Q(j%2?-1:1,BigInt(2*j+1)*BigInt(q)**BigInt(2*j+1)));return[sub(s,Q(1,111n*BigInt(q)**111n)),s]}
let a=atan(5),b=atan(239),pl=sub(mul(Q(16),a[0]),mul(Q(4),b[1])),ph=sub(mul(Q(16),a[1]),mul(Q(4),b[0])),tl=P('.4603960690441083'),tu=P('.4603960690441084');asrt(cmp(pow(tl,3),mul(Q(81,8192),pow(pl,2)))<0n&&cmp(pow(tu,3),mul(Q(81,8192),pow(ph,2)))>0n);
function logiv(x){let y=x,k=0;while(cmp(y,one)<0n){y=mul(y,Q(2));k++}let r=div(sub(y,one),add(y,one)),s=z;for(let j=0;j<45;j++)s=add(s,div(mul(Q(2),pow(r,2*j+1)),Q(2*j+1)));let rem=div(mul(Q(2),pow(r,91)),mul(Q(91),sub(one,pow(r,2))));return[s,add(s,rem),k]}
const l2=logiv(Q(2));function nlog(x){let [l,h,k]=logiv(x);return max(z,fl(sub(mul(Q(k),l2[0]),h)))}
let dens=z,K=z,S=z;asrt(saved.shell.p.length===100);
for(let j=0;j<100;j++){let p=P(saved.shell.p[j]),lo=Q(j,20),hi=Q(j+1,20),d=sub(pow(hi,3),pow(lo,3));asrt(cmp(p,z)>=0n&&cmp(p,one)<=0n);dens=add(dens,mul(p,d));K=add(K,mul(mul(p,Q(3,5)),sub(pow(hi,5),pow(lo,5))));if(cmp(p,z)>0n&&cmp(p,one)<0n)S=add(S,mul(d,sum(mul(p,nlog(p)),mul(sub(one,p),nlog(sub(one,p))))))}
asrt(eq(dens,one));K=mul(K,tu);S=mul(S,tl);asrt(cmp(K,P(saved.shell.Khi))<=0n&&cmp(S,P(saved.shell.sigma_lo))>=0n,'shell audit');
function law(a,t,mu,R,L){a=P(a);t=P(t);mu=P(mu);R=P(R);L=P(L);let A=sub(div(mu,pow(a,2)),div(Q(3,5),mul(a,R))),C=div(mul(Q(3),pow(R,2)),mul(Q(80),a));return[A,div(sum(L,neg(A),C),pow(a,3)),mul(C,pow(a,3)),div(t,pow(a,2))]}
let old=[law('1','1','.155007252','1.357688689','-.81741107'),law('1','1','.1442485','1.393858','-.81823381'),law('.75','.85','.244526030','1.331228814','-.98503947'),law('1.5','1.15','.065133109','1.425584106','-.52586464')],hot=law('1.5','1.15','.065133109','1.425584106','-.52585465');
const val=(p,x)=>sum(mul(p[0],pow(x,2)),mul(p[1],pow(x,5)),neg(div(p[2],x)));
function joint(p,x){let t=div(sub(th,one),sub(mul(p[3],pow(x,2)),one));asrt(cmp(t,z)>=0n&&cmp(t,one)<=0n);return[sum(mul(t,x),mul(sub(one,t),Q(2))),sum(mul(t,val(p,x)),mul(sub(one,t),P('-1.190592')))]}
function U(g){return min(min(sum(P('.763143205828'),mul(th,P('-1.266480344354')),mul(g,P('-.191065489890'))),sum(P('.276238'),mul(g,P('-.2290825')))),sum(P('.781172130520'),mul(th,P('-1.311833991865')),mul(g,P('-.086924699237'))))}
let lid=sum(mul(Q(9,4),P('-.62639621')),mul(cl,Q(3,2))),vertices=[['0','0','.27623764'],['.5','0','.1252875'],['2','0','-.5497125'],['0','1','-.530661869'],['.5','1','-.65835925'],['1','1','-.81741107'],['2','1','-1.190592']].map(a=>a.map(P));
function deriv(p,x,m,b){return sub(div(sum(p[0],mul(Q(5,2),mul(p[1],pow(x,3))),div(p[2],mul(Q(2),pow(x,3))),neg(div(m,mul(Q(2),x)))),p[3]),b)}

function u2(g,t){return min(min(sum(P('.763143205828'),mul(t,P('-1.266480344354')),mul(g,P('-.191065489890'))),sum(P('.276238'),mul(g,P('-.2290825')))),sum(P('.781172130520'),mul(t,P('-1.311833991865')),mul(g,P('-.086924699237'))))}
function ray(p,x,g,t){let num=sub(mul(Q(2),t),g),den=sum(mul(g,mul(p[3],pow(x,2))),neg(mul(t,x)),num),w=div(num,den);asrt(cmp(w,z)>=0n&&cmp(w,one)<=0n);let y=add(mul(w,x),mul(sub(one,w),Q(2))),thetaPrime=add(mul(w,mul(p[3],pow(x,2))),sub(one,w)),L=add(mul(w,val(p,x)),mul(sub(one,w),P('-1.190592')));asrt(eq(mul(g,thetaPrime),mul(t,y))&&cmp(y,g)>0n);return[y,thetaPrime,L]}
function kinetic(g,y,L,u){return div(sub(mul(y,u),mul(g,L)),sub(y,g))}
function support(curves,m,b,alpha){let margins=[];asrt(cmp(m,z)<0n&&cmp(m,neg(cl))>=0n);for(let p of curves){asrt(cmp(p[1],z)<0n&&cmp(p[2],z)>0n);let lo=Q(1,1000),hi=Q(10);asrt(cmp(deriv(p,lo,m,b),z)>0n&&cmp(deriv(p,hi,m,b),z)<0n);
for(let j=0;j<50;j++){let x=div(add(lo,hi),Q(2));if(cmp(deriv(p,x,m,b),z)>0n)lo=x;else hi=x}
let J=sub(sub(val(p,lo),mul(m,lo)),mul(b,mul(p[3],pow(lo,2)))),dt=mul(p[3],sub(pow(hi,2),pow(lo,2))),bound=add(J,mul(deriv(p,lo,m,b),dt));asrt(cmp(bound,alpha)<=0n,'global tangent');margins.push(fmt(sub(alpha,bound)))}
for(let [g,t,L]of vertices)asrt(cmp(sum(alpha,mul(m,g),mul(b,t)),L)>=0n,'vertex');
let ik=cmp(neg(P('1.311833991865')),b)<=0n?P('.781172130520'):K,is=cmp(neg(P('1.311833991865')),b)<=0n?P('1.311833991865'):S;asrt(cmp(ik,alpha)<=0n&&cmp(neg(is),b)<=0n,'ideal plane');return margins
}
let out=[];
for(let r of saved.rows){let g=P(r.g),t=P(r.theta),x=P(r.x),u=u2(g,t),[y,tp,L]=ray(hot,x,g,t),[yo,tpo,Lo]=ray(old[3],x,g,t),kn=kinetic(g,y,L,u),ko=kinetic(g,yo,Lo,u),v=div(kn,pow(g,2)),pauli=div(mul(Q(3,5),tl),pow(g,2));asrt(eq(y,P(r.right_g))&&eq(tp,P(r.right_theta))&&eq(kn,P(r.Knew))&&eq(ko,P(r.same_chord_no_norm))&&eq(v,P(r.physical_K_hi))&&eq(pauli,P(r.physical_Pauli_lo)));
let p=r.plane,m=P(p.m),b=P(p.beta),alpha=P(p.alpha);asrt(eq(sum(alpha,mul(m,g),mul(b,t)),u)&&cmp(kn,alpha)<0n&&cmp(alpha,ko)<0n&&eq(sub(alpha,kn),P(p.strict_margin)));
let oldMargins=support(old,m,b,alpha),full=[old[0],old[1],old[2],hot],s=r.separate_planes,sepMargins=[];
for(let p of s){let m=P(p.m),b=P(p.beta),a=P(p.alpha);asrt(eq(sum(a,mul(m,g),mul(b,t)),u)&&cmp(b,z)<0n&&cmp(a,mul(Q(3,5),tu))>=0n);sepMargins.push(support(full,m,b,a))}
let sep=sub(sub(u,mul(P(s[0].m),g)),mul(P(s[1].beta),t));asrt(eq(sep,P(r.separate_comparator_lower))&&eq(sub(sep,kn),P(r.separate_gap))&&cmp(sep,kn)>0n);
out.push({g:fmt(g),theta:fmt(t),K:fmt(kn),physical:fmt(v),oldMargins,separateMargins:sepMargins,separate:fmt(sep),separateGap:fmt(sub(sep,kn))});
}
let negatives=[],xs=['1.572141','1.598405','1.618748','1.641257','1.644370','1.670903'];
for(let j=0;j<saved.negatives.length;j++){let r=saved.negatives[j],g=P(r.g),t=P(r.theta),x=P(xs[j]),u=u2(g,t),[y,tp,L]=ray(hot,x,g,t),[yo,tpo,Lo]=ray(old[3],x,g,t),kn=kinetic(g,y,L,u),ko=kinetic(g,yo,Lo,u),alpha=div(add(kn,ko),Q(2));
let b=div(sub(sub(P('-1.190592'),alpha),div(mul(Q(2),sub(u,alpha)),g)),sub(one,div(mul(Q(2),t),g))),m=div(sub(sub(u,alpha),mul(b,t)),g);
asrt(eq(kn,P(r.Knew))&&eq(ko,P(r.same_chord_no_norm))&&eq(m,P(r.m))&&cmp(kn,ko)<0n&&cmp(m,neg(cl))<0n);negatives.push({g:fmt(g),theta:fmt(t),Knew:fmt(kn),Kold:fmt(ko),m:fmt(m),nonqualified:true})}
asrt(out.length===5&&negatives.length===6);return {Khi:fmt(K),sigmaLower:fmt(S),rows:out,negatives}
}
if(typeof require!=='undefined'&&require.main===module){const fs=require('fs');console.log(JSON.stringify(audit(JSON.parse(fs.readFileSync(process.argv[2],'utf8'))),null,2))}
