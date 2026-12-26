'use strict';
const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a<0n?-a:a}, F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]}, D=s=>{let n=s.startsWith('-')?-1n:1n;s=s.replace('-','');let [a,b='']=s.split('.');return F(n*BigInt((a||'0')+b),10n**BigInt(b.length))}, plus=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), neg=a=>[-a[0],a[1]],sub=(a,b)=>plus(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>F(a[0]**BigInt(n),a[1]**BigInt(n)),cmp=(a,b)=>a[0]*b[1]<b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0, sum=(...a)=>a.reduce(plus,F(0)),prod=(...a)=>a.reduce(mul,F(1)),min=(a,b)=>cmp(a,b)<0?a:b,max=(a,b)=>cmp(a,b)>0?a:b,str=a=>a.map(String),num=a=>Number(a[0]*10n**12n/a[1])/1e12;
const assert=(v,msg)=>{if(!v)throw Error(msg)};
const Tlo=D('.4603960690441083'),Thi=D('.4603960690441084'),Ccl=div(D('.898334805074170'),F(2)),theta0=D('1.15');let theta=theta0;
function ataniv(q){let s=F(0);for(let k=0;k<30;k++)s=plus(s,F(k%2?-1:1,BigInt(2*k+1)*BigInt(q)**BigInt(2*k+1)));return[s,plus(s,F(1,61n*BigInt(q)**61n))]}
let p5=ataniv(5),p239=ataniv(239),piLo=sub(mul(F(16),p5[0]),mul(F(4),p239[1])),piHi=sub(mul(F(16),p5[1]),mul(F(4),p239[0]));
assert(cmp(pow(Tlo,3),mul(F(81,8192),pow(piLo,2)))<0&&cmp(pow(Thi,3),mul(F(81,8192),pow(piHi,2)))>0,'Tref directed root');
function pressure(a,t,mu,R,L){
 a=D(a);t=D(t);mu=D(mu);R=D(R);L=D(L);
 let A=sub(div(mu,pow(a,2)),div(F(3),prod(F(5),a,R))),C=div(prod(F(3),pow(R,2)),mul(F(80),a)),B=sum(L,neg(A),C);
 return{A,q:div(B,pow(a,3)),c:mul(C,pow(a,3)),tau:div(t,pow(a,2))};}
let old=[pressure('1','1','.155007252','1.357688689','-.81741107'),pressure('1','1','.1442485','1.393858','-.81823381'),pressure('.75','.85','.244526030','1.331228814','-.98503947'),pressure('1.5','1.15','.065133109','1.425584106','-.52586464')];
let hot=pressure('1.5','1.15','.065133109','1.425584106','-.52585465');
function P(z,g){return sum(mul(z.A,pow(g,2)),mul(z.q,pow(g,5)),neg(div(z.c,g)))}
function upper(g){return min(min(sum(D('.763143205828'),mul(theta,D('-1.266480344354')),mul(g,D('-.191065489890'))),sum(D('.276238'),mul(g,D('-.2290825')))),sum(D('.781172130520'),mul(theta,D('-1.311833991865')),mul(g,D('-.086924699237'))))}
function chord(z,x){
 let y=mul(z.tau,pow(x,2)),t=div(sub(theta,F(1)),sub(y,F(1)));assert(cmp(t,F(0))>=0&&cmp(t,F(1))<=0,'mix');
 return [sum(mul(t,x),mul(sub(F(1),t),F(2))),sum(mul(t,P(z,x)),mul(sub(F(1),t),D('-1.190592')))];
}
// Canonical ideal trial rational shell occupations, frozen numerical proposals only.
let pp=[41137038,41036182,40834696,40533046,40131959,39632458,39035906,38344063,37559139,36683865,35721560,34676193,33552447,32355767,31092398,29769398,28394634,26976737,25525037,24049459,22560382,21068470,19584479,18119040,16682433,15284364,13933753,12638542,11405543,10240318,9147113,8128833,7187064,6322145,5533264,4818590,4175424,3600355,3089426,2638287,2242343,1896890,1597222,1338731,1116986,927786,767204,631618,517718,422513,343326,277783,223791,179526,143407,114070,90352,71265,55974,43780,34099,26448,20428,15712,12035,9180,6973,5274,3973,2980,2226,1656,1227,905,665,486,354,257,185,133,95,68,48,34,24,16,11,8,5,3,2,1,1,0,0,0,0,0,0,0].map(x=>F(x,100000000)),dn=[],dk=[];
for(let i=0;i<pp.length;i++){let a=F(i,20),b=F(i+1,20);dn.push(sub(pow(b,3),pow(a,3)));dk.push(mul(F(3,5),sub(pow(b,5),pow(a,5))))}
let err=sub(F(1),pp.reduce((s,x,i)=>plus(s,mul(x,dn[i])),F(0))),j=pp.map((x,i)=>mul(dn[i],min(x,sub(F(1),x)))).reduce((a,b,i,arr)=>cmp(b,arr[a])>0?i:a,0);pp[j]=plus(pp[j],div(err,dn[j]));assert(pp.every(x=>cmp(x,F(0))>=0&&cmp(x,F(1))<=0)&&cmp(pp.reduce((s,x,i)=>plus(s,mul(x,dn[i])),F(0)),F(1))===0,'shell density');
const GRID=10n**20n,fl=x=>F(x[0]*GRID/x[1],GRID),ce=x=>F((x[0]*GRID+x[1]-1n)/x[1],GRID);
function log01(z){assert(cmp(z,F(1))>=0&&cmp(z,F(2))<=0,'log range');let r=div(sub(z,F(1)),plus(z,F(1))),lo=F(0),hi=F(0);for(let k=0;k<30;k++){let term=div(mul(F(2),pow(r,2*k+1)),F(2*k+1));lo=plus(lo,fl(term));hi=plus(hi,ce(term))}let tail=div(mul(F(2),pow(r,61)),mul(F(61),sub(F(1),pow(r,2))));return[lo,plus(hi,ce(tail))]}
let ln2=log01(F(2));function negloglo(p){let k=0;while(cmp(p,F(1))<0){p=mul(p,F(2));k++;}return max(F(0),sub(mul(F(k),ln2[0]),log01(p)[1]))}
let K=mul(Thi,pp.reduce((s,x,i)=>plus(s,mul(x,dk[i])),F(0))),S=mul(Tlo,pp.reduce((s,x,i)=>cmp(x,F(0))===0||cmp(x,F(1))===0?s:plus(s,mul(dn[i],sum(mul(x,negloglo(x)),mul(sub(F(1),x),negloglo(sub(F(1),x)))))),F(0)));
assert(cmp(K,D('.913'))<0&&cmp(S,D('1.43'))>0,'ideal shell');
function betaAt(z,x,m){return div(sum(z.A,mul(F(5,2),mul(z.q,pow(x,3))),div(z.c,mul(F(2),pow(x,3))),neg(div(m,mul(F(2),x)))),z.tau)}
function maximum(z,m,beta){
 assert(cmp(z.q,F(0))<0&&cmp(z.c,F(0))>0&&cmp(m,F(0))<0,'concave shift');
 let lo=F(1,1000),hi=F(10);assert(cmp(betaAt(z,lo,m),beta)>0&&cmp(betaAt(z,hi,m),beta)<0,'root bracket');
 for(let i=0;i<42;i++){let md=div(plus(lo,hi),F(2));if(cmp(betaAt(z,md,m),beta)>0)lo=md;else hi=md}
 let A=sub(z.A,mul(beta,z.tau));
 // Independent outward maximum over root bracket using monotone pieces.
 let bound=sum(mul(A,pow(cmp(A,F(0))>=0?hi:lo,2)),mul(z.q,pow(lo,5)),neg(div(z.c,hi)),neg(mul(m,hi)));
 return {lo,hi,bound};
}
let vertices=[['0','0','.27623764'],['.5','0','.1252875'],['2','0','-.5497125'],['0','1','-.530661869'],['.5','1','-.65835925'],['1','1','-.81741107'],['2','1','-1.190592']].map(x=>x.map(D));

function raychord(z,x,g){
 let y=mul(z.tau,pow(x,2)),d0=sub(F(1),div(mul(F(2),theta),g)),d1=sub(y,div(mul(theta,x),g)),p=div(d0,sub(d0,d1));assert(cmp(p,F(0))>=0&&cmp(p,F(1))<=0,'ray mix');
 return [sum(mul(p,x),mul(sub(F(1),p),F(2))),sum(mul(p,P(z,x)),mul(sub(F(1),p),D('-1.190592')))];
}

const n=x=>Number(x[0])/Number(x[1]);
function plane(g,U,m,b,full) {let a=sub(sub(U,mul(m,g)),mul(b,theta)), cs=(full?[old[0],old[1],old[2],hot]:old).map(z=>sub(a,maximum(z,m,b).bound)), vs=vertices.map(([x,y,l])=>sub(sum(a,mul(m,x),mul(b,y)),l));let ik=cmp(neg(D('1.311833991865')),b)<=0?D('.781172130520'):K,is=cmp(neg(D('1.311833991865')),b)<=0?D('1.311833991865'):S;return {a,m,b,cs,vs,ok:cmp(m,neg(Ccl))>=0&&cmp(b,F(0))<0&&cmp(a,mul(F(3,5),Thi))>=0&&cs.every(v=>cmp(v,F(0))>=0)&&vs.every(v=>cmp(v,F(0))>=0)&&cmp(ik,a)<=0&&cmp(neg(is),b)<=0};}

function ser(o){if(typeof o==="bigint")return String(o);if(Array.isArray(o))return o.map(ser);if(o&&typeof o==="object")return Object.fromEntries(Object.entries(o).map(([k,v])=>[k,ser(v)]));return o}
let cases=[['.55','.5','1.505','-.449','-1.0195','-.183','-1.3115','-.383849','-1.297395','1.3'],['.65','.65','1.5425','-.449','-1.038','-.257','-1.4307','-.333918','-1.423211','1.3'],['.85','.85','1.565','-.449','-1.032','-.203','-1.4307','-.415287','-1.4301','1.4']];
let rows=[];for(let [gs,ts,xs,...p]of cases){theta=D(ts);let g=D(gs),x=D(xs),y=mul(hot.tau,pow(x,2)),dx=sub(x,g),dy=sub(y,theta),U=upper(g),l=P(hot,x);
assert(cmp(dx,F(0))>0&&cmp(dy,F(0))>0,'right mixed direction');let planes=[plane(g,U,D(p[0]),D(p[1]),true),plane(g,U,D(p[2]),D(p[3]),true),plane(g,U,D(p[4]),D(p[5]),false)];
assert(planes.every(v=>v.ok),'global plane');let ratio=div(dy,dx),z=div(sub(l,U),dx),sep=sum(planes[0].m,mul(ratio,planes[1].b)),prior=sum(planes[2].m,mul(ratio,planes[2].b));
assert(cmp(z,sep)>0&&cmp(z,prior)>0,'strict separable and old joint');const vcut=D('-.44'),sCut=D(p[6]),conditionalSigma=div(sub(vcut,z),ratio),conditionalV=sum(z,mul(ratio,sCut));assert(cmp(conditionalSigma,neg(planes[1].b))<0&&cmp(conditionalV,planes[0].m)>0,'conditional rescue vs marginals');
rows.push({g,theta,x,y,U,L:l,lambda:ratio,z,separate_floor_at_most:sep,separate_information_gain_at_least:sub(z,sep),old_joint_floor_at_most:prior,old_joint_gain_at_least:sub(z,prior),conditional_v_reference_upper:vcut,conditional_sigma_upper:conditionalSigma,conditional_sigma_threshold:sCut,conditional_v_reference_lower:conditionalV,physical_v_lower_given_sigma:div(conditionalV,g),planes});
}
let nonqualifications=[];
for(let [gs,ts,xs] of [['.7','.7','1.55'],['.8','.75','1.5575'],['.9','.9','1.5725']]){
 let g=D(gs),x=D(xs);theta=D(ts);let U=upper(g),z=old[3],y=mul(z.tau,pow(x,2)),dx=sub(x,g),dy=sub(y,theta),yp=mul(F(2),mul(z.tau,x)),p=sub(P(z,x),U),dp=sum(mul(F(2),mul(z.A,x)),mul(F(5),mul(z.q,pow(x,4))),div(z.c,pow(x,2))),b=div(sub(p,mul(dx,dp)),sub(dy,mul(dx,yp))),m=sub(dp,mul(yp,b));assert(cmp(b,neg(S))<0,'simple ideal comparator failure');nonqualifications.push({g,theta,x,m,b,available_ideal_entropy_lower:S,status:'proposed matched old support plane fails available ideal affine dominance; no global strict claim from this candidate'});}
console.log(JSON.stringify(ser({rows,nonqualifications,shell:{Khi:K,sigma_lo:S,p:pp,adjustment_index:j}})));
