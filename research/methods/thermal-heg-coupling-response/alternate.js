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
let out=[];
for(let r of saved.rows){let g=P(r.g),u=U(g),x=P(r.hot_x),[y,L]=joint(hot,x),[yy,LL]=joint(old[3],x),n=div(sub(L,u),sub(y,g)),o=div(sub(LL,u),sub(yy,g)),l=max(neg(cl),n),lV=div(l,g),uV=div(sub(u,lid),pow(g,2));
 for(let [a,b]of [[u,r.U],[y,r.mix_g],[L,r.mix_L],[n,r.candidate],[o,r.same_chord_no_norm],[l,r.selected],[lV,r.physical_V_lower],[uV,r.physical_V_upper],[lid,r.ideal_ref_lower]])asrt(eq(a,P(b)),'row equality');
 asrt(cmp(lV,uV)<=0n&&cmp(uV,z)<0n&&cmp(y,g)>0n);
 let rr={g:fmt(g),lower:fmt(lV),upper:fmt(uV),strict:false};
 if(r.plane){let m=P(r.plane.m),b=P(r.plane.beta),alpha=sub(sub(u,mul(m,g)),mul(b,th));asrt(eq(alpha,P(r.plane.alpha))&&cmp(n,m)>0n&&cmp(m,neg(cl))>0n&&cmp(m,z)<0n);
 let margins=[];for(let p of old){asrt(cmp(p[1],z)<0n&&cmp(p[2],z)>0n);let lo=Q(1,1000),hi=Q(10);asrt(cmp(deriv(p,lo,m,b),z)>0n&&cmp(deriv(p,hi,m,b),z)<0n);
 for(let j=0;j<50;j++){let x=div(add(lo,hi),Q(2));if(cmp(deriv(p,x,m,b),z)>0n)lo=x;else hi=x}
 // Independent concave tangent upper: J(t*) ≤ J(t_lo)+J'(t_lo)(t_hi−t_lo)
 let J=sub(sub(val(p,lo),mul(m,lo)),mul(b,mul(p[3],pow(lo,2)))),dt=mul(p[3],sub(pow(hi,2),pow(lo,2))),bound=add(J,mul(deriv(p,lo,m,b),dt));asrt(cmp(bound,alpha)<=0n,'support tangent');
 margins.push(fmt(sub(alpha,bound)))}
 for(let [g,t,L]of vertices)asrt(cmp(sum(alpha,mul(m,g),mul(b,t)),L)>=0n,'vertex');
 let ik=cmp(g,Q(1,2))<=0n?P('.781172130520'):K,is=cmp(g,Q(1,2))<=0n?P('1.311833991865'):S;asrt(cmp(ik,alpha)<=0n&&cmp(neg(is),b)<=0n,'ideal plane');
 rr.strict=true;rr.margins=margins;rr.gain=fmt(sub(n,m));
 }else asrt(cmp(n,neg(cl))<=0n);
 out.push(rr)
}
asrt(out.length===10&&out.filter(x=>x.strict).length===6);return{Khi:fmt(K),sigmaLower:fmt(S),rows:out}
}
if(typeof require!=='undefined'&&require.main===module){const fs=require('fs');console.log(JSON.stringify(audit(JSON.parse(fs.readFileSync(process.argv[2],'utf8'))),null,2))}
