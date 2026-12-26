'use strict';
const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a<0n?-a:a}, F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]}, D=s=>{let n=s.startsWith('-')?-1n:1n;s=s.replace('-','');let [a,b='']=s.split('.');return F(n*BigInt((a||'0')+b),10n**BigInt(b.length))}, plus=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), neg=a=>[-a[0],a[1]],sub=(a,b)=>plus(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>F(a[0]**BigInt(n),a[1]**BigInt(n)),cmp=(a,b)=>a[0]*b[1]<b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0, sum=(...a)=>a.reduce(plus,F(0)),prod=(...a)=>a.reduce(mul,F(1)),min=(a,b)=>cmp(a,b)<0?a:b,max=(a,b)=>cmp(a,b)>0?a:b,str=a=>a.map(String),num=a=>Number(a[0]*10n**12n/a[1])/1e12;
const assert=(v,msg)=>{if(!v)throw Error(msg)};
const Tlo=D('.4603960690441083'),Thi=D('.4603960690441084'),Ccl=div(D('.898334805074170'),F(2)),theta=D('1.15');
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
const tests=[['.3','1.5'],['.4','1.5'],['.5','1.5'],['.6','1.525268','-.415555'],['.65','1.538458','-.426802'],['.7','1.550943','-.438719'],['.75','1.563009'],['.8','1.574847'],['.9','1.598384'],['1','1.622436']];
const Lid=sum(mul(D('2.25'),D('-.62639621')),mul(Ccl,D('1.5')));let rows=[];
for(let [gs,xs,ms]of tests){
 let g=D(gs),x=D(xs),U=upper(g),[y,L]=chord(hot,x),[yo,Lo]=chord(old[3],x),newcap=div(sub(L,U),sub(y,g)),oldcap=div(sub(Lo,U),sub(yo,g)),best=max(neg(Ccl),newcap);
 let plo=div(best,g),phi=div(sub(U,Lid),pow(g,2));assert(cmp(plo,phi)<=0&&cmp(phi,F(0))<0,'potential interval');
 let out={physical_V_lower:str(plo),physical_V_upper:str(phi),ideal_ref_lower:str(Lid),g:str(g),rs:str(mul(F(2),g)),theta:str(theta),U:str(U),hot_x:str(x),mix_g:str(y),mix_L:str(L),candidate:str(newcap),same_chord_no_norm:str(oldcap),classical:str(neg(Ccl)),selected:str(best),improvedClassical:cmp(best,neg(Ccl))>0};
 if(out.improvedClassical){
  let m=ms?D(ms):div(plus(newcap,oldcap),F(2)),beta=ms?div(sub(sub(D('-1.190592'),U),mul(m,sub(F(2),g))),sub(F(1),theta)):betaAt(old[3],x,m),alpha=sub(sub(U,mul(m,g)),mul(beta,theta));
  assert(cmp(m,neg(Ccl))>0&&cmp(newcap,m)>0,'strict global comparator');
  let cert=old.map(z=>maximum(z,m,beta));assert(cert.every(v=>cmp(v.bound,alpha)<=0),'old pressure supporting plane '+gs);
  let vm=vertices.map(([a,t,L])=>sub(sum(alpha,mul(m,a),mul(beta,t)),L));assert(vm.every(v=>cmp(v,F(0))>=0),'old surface supporting plane '+gs);
  let ik=ms?K:D('.781172130520'),is=ms?S:D('1.311833991865');assert(cmp(ik,alpha)<=0&&cmp(neg(is),beta)<=0,'old ideal affine '+gs);
  out.plane={m:str(m),beta:str(beta),alpha:str(alpha),pressure:cert.map(c=>({lo:str(c.lo),hi:str(c.hi),margin:str(sub(alpha,c.bound))})),vertex_margins:vm.map(str),ideal_Khi:str(ik),ideal_sigma_lo:str(is),strict_margin:str(sub(newcap,m))};
 }
 rows.push(out);
}
assert(rows.filter(r=>r.plane).length===6,'win count');
console.log(JSON.stringify({shell:{p:pp.map(str),adjustment_index:j,adjustment:str(div(err,dn[j])),Khi:str(K),sigma_lo:str(S)},rows}));
