const gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t;}return a<0n?-a:a;};
function q(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error('zero');if(b<0n){a=-a;b=-b;}let g=gcd(a,b);return[a/g,b/g];}
const P=s=>{let z=String(s);if(z.includes('/'))return q(...z.split('/'));let[a,b='']=z.split('.');return q(a+b,10n**BigInt(b.length));},A=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>q(a[0]*b[0],a[1]*b[1]),N=a=>q(-a[0],a[1]),S=(a,b)=>A(a,N(b)),D=(a,b)=>q(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>q(a[0]**BigInt(n),a[1]**BigInt(n)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.join('/'),abs=a=>a[0]<0n?N(a):a,min=(a,b)=>cmp(a,b)<=0n?a:b,max=(a,b)=>cmp(a,b)>=0n?a:b,sum=a=>a.reduce(A,q(0));
function ck(c,m){if(!c)throw Error(m);}
const comb=(n,k)=>{let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n+1-j)/BigInt(j);return x;},fac=[1n];for(let j=1;j<=64;j++)fac.push(fac[j-1]*BigInt(j));
function atan(d,n){let t=sum(Array.from({length:n},(_,j)=>q(j%2?-1:1,BigInt(2*j+1)*BigInt(d)**BigInt(2*j+1))));let s=A(t,q(n%2?-1:1,BigInt(2*n+1)*BigInt(d)**BigInt(2*n+1)));return[min(t,s),max(t,s)];}
const a=atan(5,32),b=atan(239,16),pi=[S(M(q(16),a[0]),M(q(4),b[1])),S(M(q(16),a[1]),M(q(4),b[0]))];
function sqrtI(x){let scale=10n**35n,lo=0n,hi=scale;while(hi*hi*x[1]<=x[0]*scale*scale)hi*=2n;while(hi-lo>1n){let m=(lo+hi)/2n;if(m*m*x[1]<=x[0]*scale*scale)lo=m;else hi=m;}return[q(lo,scale),q(hi,scale)];}
const ci=[D(q(1),sqrtI(pi[1])[1]),D(q(1),sqrtI(pi[0])[0])];
function low(x,scale=10n**18n){let n=x[0]*scale/x[1];if(x[0]<0n&&x[0]*scale%x[1])n--;return q(n,scale);}
function Hpoly(u){let H=Array(2*u.length).fill(null).map(()=>q(0));for(let j=0;j<u.length;j++){let n=2*j+1;for(let k=0;k<=n;k++)H[k]=A(H[k],M(P(u[j]),q((-2n)**BigInt(k)*comb(n,k),fac[k])));}return H;}
function hor(H,y){return H.slice().reverse().reduce((r,c)=>A(M(r,y),c),q(0));}
function Glo(H,s){
 let y=pow(s,2),hs=hor(H,y),n=40,term=s,er=q(0),ex=q(1),v=q(1);
 for(let j=0;j<n;j++){er=A(er,D(term,q(2*j+1)));term=D(M(N(term),y),q(j+1));
   if(j>0){v=D(M(v,y),q(j));ex=A(ex,v);}
 }
 ck(cmp(term,q(0))>=0n&&cmp(er,q(0))>=0n&&cmp(y,q(n+1))<0n,'Taylor tail');
 let erHi=A(er,D(term,q(2*n+1))),erfc=S(q(1),M(M(q(2),ci[1]),erHi)),next=D(M(v,y),q(n)),expLo=D(q(1),A(ex,D(next,S(q(1),D(y,q(n+1)))))),expHi=D(q(1),ex);
 return A(erfc,M(M(s,hs),cmp(hs,q(0))>=0n?expLo:expHi));
}
function certMonotone(H,maxS,firstRootLo){
 let y=pow(maxS,2),d=H.length;
 let R=H.map((h,j)=>S(M(q(2*j+1,2),h),j?H[j-1]:q(0)));R.push(N(H.at(-1)));R[0]=S(R[0],ci[0]);
 // Exact Bernstein over whole interval, split adaptive if necessary; independent from prior Sturm.
 let cells=0,stack=[[q(0),y]],margin=null;
 while(stack.length){let [l,r]=stack.pop();cells++;
  let c=Array.from({length:d+1},(_,j)=>M(pow(S(r,l),j),sum(Array.from({length:d-j+1},(_,h)=>M(M(R[j+h],q(comb(j+h,j))),pow(l,h))))));
  let B=Array.from({length:d+1},(_,k)=>sum(Array.from({length:k+1},(_,j)=>M(c[j],q(comb(k,j),comb(d,j))))));
  let upper=B.reduce(max,q(-1000000));
  if(cmp(upper,q(0))<0n){margin=margin===null?upper:max(margin,upper);continue;}
  ck(cells<4096,'monotone proof budget');let m=D(A(l,r),q(2));stack.push([l,m],[m,r]);
 }
 ck(cmp(y,P(firstRootLo))<0n,'prior Sturm first root crosscheck');
 return {cells,upper:str(margin)};
}

function nearKinetic(sel,shapes){
const one=q(1),zero=q(0),two=q(2),S12=10n**12n,capMon=P("1.905");
let shapes2=shapes.map(z=>{let H=Hpoly(z.u),C=P(z.C),mono=certMonotone(H,capMon,z.firstRootLo);ck(cmp(S(M(two,ci[1]),sum(z.u.map(P))),C)<=0n,'C');return {...z,H,C,mono}});
let cache=new Map();function w(z,x){if(cmp(x,capMon)>0n)return zero;let key=z.name+str(x);if(!cache.has(key)){let y=Glo(z.H,x);cache.set(key,max(zero,low(D(y,x),10n**22n)))}return cache.get(key);}
function feas(Q,m,G,B,rs,K,Pc,Qc,usePauli){let pc=M(Pc,q(1,2)),qc=M(Qc,q(1,2)),pmax=S(one,Q),budget=S(B,M(qc,Q));if(usePauli){let b=S(budget,D(K,rs));if(cmp(b,zero)<0n)return false;if(cmp(pc,zero)>0n)pmax=min(pmax,D(b,pc));}
if(cmp(pmax,zero)<0n)return false;
if(cmp(Q,M(m,pmax))<=0n)return true;
let A0=M(q(8),M(pow(G,2),rs)),a=A(pow(m,2),M(A0,pc)),b=A(M(two,M(Q,m)),M(A0,S(budget,M(pc,Q))));
let pv=max(zero,min(pmax,D(b,M(two,a)))),T=S(budget,M(pc,pv)),F=S(pow(S(Q,M(m,pv)),2),M(A0,M(T,A(Q,pv))));
return cmp(T,zero)>=0n&&cmp(F,zero)<=0n;
}
function bound(args){if(feas(one,...args))return one;let a=0n,b=S12;while(b-a>1n){let m=(a+b)/2n;if(feas(q(m,S12),...args))a=m;else b=m}return q(b,S12)}
let out=[];for(let row of sel.rows)for(let center of [row.center,row.triangularReference])for(let delta of row.radii){let a=S(P(center),P(delta)),b=A(P(center),P(delta)),m=D(S(pow(b,2),pow(a,2)),pow(a,2)),G=D(S(pow(b,2),pow(a,2)),M(two,a));ck(cmp(a,zero)>0n&&cmp(M(q(4),pow(b,2)),D(M(q(2*row.N),pi[0]),sqrtI(q(3))[1]))<0n,'torus guard');let forms=[];for(let z of shapes2){let B=A(P(row.U),z.C),rs=P(row.rs),K=P(row.K),wp=w(z,a),wq=w(z,b);ck(cmp(wp,wq)>=0n&&cmp(B,D(K,rs))>0n,'positive budget');let base=bound([m,G,B,rs,K,zero,zero,false]),joint=bound([m,G,B,rs,K,wp,wq,true]);ck(cmp(joint,base)<=0n,'joint');forms.push({shape:z.name,B:str(B),wp:str(wp),wq:str(wq),kinetic:str(base),joint:str(joint)});}
let kin=forms.reduce((a,b)=>cmp(P(a.kinetic),P(b.kinetic))<=0n?a:b),joint=forms.reduce((a,b)=>cmp(P(a.joint),P(b.joint))<=0n?a:b);
out.push({id:row.id,center,delta,a:str(a),b:str(b),m:str(m),G:str(G),forms,kinetic:kin.kinetic,final:joint.joint,strict:cmp(P(joint.joint),one)<0n,jointGain:cmp(P(joint.joint),P(kin.kinetic))<0n,allTagsCap:joint.joint,atLeast90Cap:str(min(one,D(P(joint.joint),q(9,10))))});}
return{mono:shapes2.map(z=>({name:z.name,mono:z.mono})),rows:out};
}

function controlNear(sel,out){
let checks=0,scaleChecks=0;
const one=q(1),zero=q(0),step=q(1,10n**12n);
for(let row of out.rows){let meta=sel.rows.find(x=>x.id===row.id),m=P(row.m),g=P(row.G),rs=P(meta.rs),K=P(meta.K);
for(let f of row.forms)for(let joint of [false,true]){let B=P(f.B),c=joint?D(P(f.wp),q(2)):zero,d=joint?D(P(f.wq),q(2)):zero,A0=M(q(8),M(pow(g,2),rs));
function residual(x,p){let E=S(S(B,M(c,p)),M(d,x)),z=max(zero,S(x,M(m,p)));return S(pow(z,2),M(A0,M(E,A(p,x))))}
function calc(x){let Pmax=S(one,x),E=S(B,M(d,x));if(joint){E=S(E,D(K,rs));if(cmp(E,zero)<0n)return {ok:false,p:zero};if(cmp(c,zero)>0n)Pmax=min(Pmax,D(E,c));}
if(cmp(Pmax,zero)<0n)return {ok:false,p:zero};
let p0=cmp(m,zero)>0n?D(x,m):Pmax;
let cand=[zero,Pmax,min(Pmax,p0)];let a=A(pow(m,2),M(A0,c)),bb=A(M(q(2),M(m,x)),M(A0,S(B,M(A(c,d),x))));let pstar=D(bb,M(q(2),a));cand.push(max(zero,min(min(Pmax,p0),pstar)));
// For zeroed LHS, Pauli guard or E>=0 ensures feasible. Otherwise quadratic min chosen.
let vals=cand.map(p=>({p,v:residual(x,p)})).sort((a,b)=>cmp(a.v,b.v)<0n?-1:cmp(a.v,b.v)>0n?1:0);return {ok:cmp(vals[0].v,zero)<=0n,p:vals[0].p};}
let x=P(joint?f.joint:f.kinetic),lo=cmp(x,one)===0n?one:S(x,step);ck(calc(lo).ok,'outward lo');if(cmp(x,one)<0n)ck(!calc(x).ok,'outward hi');checks++;
let p=calc(lo).p;for(let s of [q(1,2),q(1,10),q(9,10)]){let y=M(s,lo),z=M(s,p);ck(cmp(residual(y,z),zero)<=0n&&cmp(A(y,z),one)<=0n,'scale feasibility');scaleChecks++}
}}
return {checks,scaleChecks};}

function electroComparator(sel,out,shapes){let rows=[];for(let x of out.rows){let meta=sel.rows.find(z=>z.id===x.id),forms=x.forms.map(f=>{let z=shapes.find(z=>z.name===f.shape),w=P(f.wq),slack=S(P(z.C),P(meta.c));ck(cmp(slack,q(0))>0n,'slack');let cap=cmp(w,q(0))>0n?min(q(1),D(M(q(2),slack),w)):q(1);return {shape:z.name,cap:str(cap)}});rows.push({id:x.id,center:x.center,delta:x.delta,forms,best:forms.reduce((a,b)=>cmp(P(a.cap),P(b.cap))<=0n?a:b).cap})}return rows}
