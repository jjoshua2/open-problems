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
const tests=[['.4','.6','1.503330','.8917975'],['.4','.75','1.515639','.93375817'],['.6','.8','1.531596','.9911338'],['.6','.9','1.544446','1.03987382'],['.6','1','1.557893','1.09341905']];
const rows=[];
const separateProposals=[['-.42','-1.235134','-.38','-1.305966'],['-.43','-1.262030','-.39','-1.325460'],['-.44','-1.281986','-.40','-1.364967'],['-.445','-1.330470','-.415','-1.383289'],['-.449','-1.383953','-.43','-1.405549']];let ti=0;
for(let [ts,gs,xs,as]of tests){
 theta=D(ts);let g=D(gs),x=D(xs),alpha=D(as),U=upper(g),[y,L]=raychord(hot,x,g),[yo,Lo]=raychord(old[3],x,g),c=sub(div(y,g),F(1)),Knew=div(sub(mul(plus(F(1),c),U),L),c),Kold=div(sub(mul(plus(F(1),c),U),Lo),c);
 let beta=div(sub(sub(D('-1.190592'),alpha),div(mul(F(2),sub(U,alpha)),g)),sub(F(1),div(mul(F(2),theta),g))),m=div(sub(sub(U,alpha),mul(beta,theta)),g);
 assert(cmp(Knew,alpha)<0&&cmp(alpha,Kold)<0&&cmp(m,neg(Ccl))>0,'kinetic plane split');
 let cert=old.map(z=>maximum(z,m,beta));assert(cert.every(v=>cmp(v.bound,alpha)<=0),'curve max '+gs);
 let vm=vertices.map(([a,t,L])=>sub(sum(alpha,mul(m,a),mul(beta,t)),L));assert(vm.every(v=>cmp(v,F(0))>=0),'surface vertices');
 let ik=cmp(neg(D('1.311833991865')),beta)<=0?D('.781172130520'):K,is=cmp(neg(D('1.311833991865')),beta)<=0?D('1.311833991865'):S;
 assert(cmp(ik,alpha)<=0&&cmp(neg(is),beta)<=0,'ideal plane');
 const ss=separateProposals[ti++].map(D),full=[old[0],old[1],old[2],hot];let cert2=[];
 for(let a=0;a<2;a++){
  let mm=ss[2*a],bb=ss[2*a+1],aa=sub(sub(U,mul(mm,g)),mul(bb,theta));
  assert(cmp(mm,neg(Ccl))>=0&&cmp(bb,F(0))<0&&cmp(aa,mul(F(3,5),Thi))>=0,'separate physical constraints');
  let pp=full.map(z=>maximum(z,mm,bb));assert(pp.every(v=>cmp(v.bound,aa)<=0),'separate full curve plane');
  let vv=vertices.map(([a,t,L])=>sub(sum(aa,mul(mm,a),mul(bb,t)),L));assert(vv.every(v=>cmp(v,F(0))>=0),'separate full vertex plane');
  let kk=cmp(neg(D('1.311833991865')),bb)<=0?D('.781172130520'):K,si=cmp(neg(D('1.311833991865')),bb)<=0?D('1.311833991865'):S;assert(cmp(kk,aa)<=0&&cmp(neg(si),bb)<=0,'separate full ideal plane');
  cert2.push({m:str(mm),beta:str(bb),alpha:str(aa),pressure_margins:pp.map(v=>str(sub(aa,v.bound))),vertex_margins:vv.map(str),ideal_Khi:str(kk),ideal_sigma_lo:str(si)});
 }
 let sep=sub(sub(U,mul(ss[0],g)),mul(ss[3],theta));assert(cmp(sep,Knew)>0,'separate gap');
 rows.push({separate_comparator_lower:str(sep),separate_gap:str(sub(sep,Knew)),separate_planes:cert2,theta:str(theta),rs:str(mul(F(2),g)),g:str(g),x:str(x),right_g:str(y),right_theta:str(mul(theta,div(y,g))),Knew:str(Knew),same_chord_no_norm:str(Kold),physical_K_hi:str(div(Knew,pow(g,2))),physical_Pauli_lo:str(div(mul(F(3,5),Tlo),pow(g,2))),plane:{alpha:str(alpha),m:str(m),beta:str(beta),pressure:cert.map(c=>({lo:str(c.lo),hi:str(c.hi),margin:str(sub(alpha,c.bound))})),vertex_margins:vm.map(str),ideal_Khi:str(ik),ideal_sigma_lo:str(is),strict_margin:str(sub(alpha,Knew))}});
}
const negatives=[];
for(let [ts,gs,xs]of [['.6','1.1','1.572141'],['.85','1.1','1.598405'],['.85','1.2','1.618748'],['.85','1.3','1.641257'],['1','1.2','1.644370'],['1','1.3','1.670903']]){
 theta=D(ts);let g=D(gs),x=D(xs),U=upper(g),[y,L]=raychord(hot,x,g),[,Lo]=raychord(old[3],x,g),c=sub(div(y,g),F(1)),Knew=div(sub(mul(plus(F(1),c),U),L),c),Kold=div(sub(mul(plus(F(1),c),U),Lo),c),alpha=div(plus(Knew,Kold),F(2));
 let beta=div(sub(sub(D('-1.190592'),alpha),div(mul(F(2),sub(U,alpha)),g)),sub(F(1),div(mul(F(2),theta),g))),m=div(sub(sub(U,alpha),mul(beta,theta)),g);
 assert(cmp(m,neg(Ccl))<0,'negative comparator scope');negatives.push({theta:str(theta),g:str(g),Knew:str(Knew),same_chord_no_norm:str(Kold),m:str(m),failure:'global ideal-minus-Luo support plane condition m>=-Dcl fails; no all-old-hull strict claim'});
}
console.log(JSON.stringify({rows,negatives,shell:{Khi:str(K),sigma_lo:str(S),p:pp.map(str),adjustment_index:j}}));
