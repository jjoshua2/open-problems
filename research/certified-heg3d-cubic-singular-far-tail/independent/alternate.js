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
function hor(H,y){return H.slice().reverse().reduce((r,c)=>A(M(r,y),c),q(0));}

function independent(I,prior,sel,full,initial,har){
const check=(x,m)=>{if(!x)throw Error(m)},eq=(a,b)=>cmp(a,b)===0n,la=(a,b)=>{let r=Array(a.length+b.length-1).fill(q(0));for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)r[i+j]=A(r[i+j],M(a[i],b[j]));return r};
const dec=x=>Number(x[0]*10n**12n/x[1])/1e12;
function shape(params,free){let J=20+free.length,cs=params.slice(7).map(x=>M(P(x),q(8))),b=[q(1)];for(let a of params.slice(0,7).map(P)){let r=[q(1,2),N(a),q(1,2)];b=la(la(b,r),r)}let cols=[];for(let i=0;i<7+free.length;i++){let d=J-(b.length-1)/2;cols.push([...Array(d).fill(q(0)),...b,...Array(d).fill(q(0))]);b=la(b,[q(-1,2),q(1),q(-1,2)])}
function knots(b){let a=Array(2*J+7).fill(q(0));for(let i=0;i<b.length;i++)for(let k=0;k<=6;k++)a[i+6-k]=A(a[i+6-k],M(b[i],q((-1n)**BigInt(k)*comb(6,k))));return a}
function deriv(kn,s,k){let o=q(0);for(let i=0;i<kn.length;i++){let t=S(q(i-J-3),s);if(t[0]>0n)o=A(o,M(kn[i],pow(t,6-k)))}return M(o,q((-1n)**BigInt(k),fac[6-k]))}
let ks=cols.map(knots);let m=[cols.map(sum),...cs.flatMap(s=>[ks.map(k=>deriv(k,s,0)),ks.map(k=>deriv(k,s,1))])].map((r,i)=>[...r.slice(0,7),S(q(i===0?1:0),sum(free.map((s,j)=>M(P(s),r[7+j]))))]);
for(let j=6;j>=0;j--){let k=m.findIndex((r,i)=>i<=j&&r[j][0]!==0n);check(k>=0,"pivot");[m[j],m[k]]=[m[k],m[j]];let v=m[j][j];m[j]=m[j].map(x=>D(x,v));for(let i=0;i<j;i++){let v=m[i][j];m[i]=m[i].map((x,z)=>S(x,M(v,m[j][z])))}}
let cf=[];for(let j=0;j<7;j++)cf.push(S(m[j][7],sum(cf.map((v,i)=>M(v,m[j][i])))));cf.push(...free.map(P));b=Array.from({length:2*J+1},(_,i)=>sum(cols.map((c,j)=>M(c[i],cf[j]))));let kn=knots(b);
check(eq(sum(b),q(1))&&eq(deriv(kn,q(0),0),q(1,2))&&cs.every(s=>!deriv(kn,s,0)[0]&&!deriv(kn,s,1)[0]),"contact");
let bounds=[];for(let n=0;cmp(q(n),cs[0])<0n;n++){let l=q(n),r=min(q(n+1),cs[0]);let z=Array.from({length:5},(_,k)=>D(sum(kn.map((v,i)=>{let t=q(i-J-3);return cmp(t,l)>0n?M(v,M(pow(S(t,l),4-k),pow(S(t,r),k))):q(0)})),q(24)));check(z.every(v=>v[0]>=0n),"Bernstein");bounds.push(z.map(str))}
let g0=M(q(-8),deriv(kn,q(0),1)),m2=D(sum(b.map((v,i)=>M(v,q(2*(i-J)**2+1,2)))),q(64)),L=D(sum(b.map((v,i)=>M(abs(v),q(2*(i-J)**2+1,2)))),q(64));
return {b,cs,H:s=>deriv(kn,s,0),Hp:s=>deriv(kn,s,1),g0,m2,L,bounds};}

const eqs=(v,s,m)=>check(eq(v,P(s)),m),sc=10n**35n;
function sqrt2(){let n=2n*sc*sc,x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)/2n;if(y>=x)break;x=y}return [q(x,sc),q(x+1n,sc)]}
let shapes={extended:shape(["-.987","-.902","-.753","-.582","-.191",".101",".62394","1.1422","1.871","2.245"],["-1.078496",".509093","-.309343"]),local2:shape(["-.989879","-.906603","-.751100","-.602524","-.225999",".085618",".609645","1.133376","1.838980","2.219489"],[])},SQ=sqrt2(),G=M(q(5),SQ[1]),K=D(M(q(8,3),pi[1]),SQ[0]),counts={farWins:0,farNonwins:0,nearWins:0,nearNonwins:0,initialComparatorFalseWins:0},out=[];
let memo=new Map;
for(let [i,r] of I.rows.entries()){let z=shapes[r.shape],rho=P(r.scale),C=A(D(z.g0,rho),M(q(3,4),M(pow(rho,2),z.m2))),B=M(q(2),S(C,P(r.c))),p=prior[i];check(r.id===p.id||!r.id&&!p.id,"id");eqs(C,p.C,"prior C");eqs(B,p.B,"prior B");
function f(d){let key=r.shape+":"+r.scale+":"+str(d);if(memo.has(key))return memo.get(key);let s=D(M(q(8),d),rho),u=q(0),v=q(0);if(cmp(s,z.cs[0])<0n){u=D(M(q(2),z.H(s)),d);v=D(M(q(2),S(z.H(s),M(s,z.Hp(s)))),M(q(3),pow(d,4)))}let o=[u,v];memo.set(key,o);return o}
let cache=[];for(let i=25;i<=250;i++){let d=q(i,100),[u,v]=f(d);if(v[0]>0n)cache.push({d,u,v,y:pow(d,3)});}
let old=r.id?I.prior.rows.find(x=>x.id===r.id):I.prior.tdl.find(x=>x.rs===r.rs),Nsite=r.id?+r.id.split("_")[1]:null,Lrho=M(pow(rho,2),z.L),aq=["1/2","1","3/2"].map(Q=>S(q(1),M(q(1,2),M(pow(P(Q),2),Lrho))));check(aq.every(x=>x[0]>0n),"Q");
for(let [j,s] of sel.cutoffs.entries()){let a=P(s),a3=pow(a,3),[u]=f(a),m=min(q(1),D(G,a3)),m8=min(q(1),D(q(8),a3)),kGuard=Nsite?M(q(3*Nsite*Nsite),pow(pi[0],2)):null,k1=!kGuard||cmp(kGuard,pow(a,6))>0n,k0=!kGuard||cmp(kGuard,M(q(64),pow(a,6)))>0n,kepler=ok=>ok?min(q(1),D(K,a3)):q(1),oldClose=u[0]?min(q(1),D(B,u)):q(1),pc=old.real.find(t=>eq(P(t.b),a));if(pc)oldClose=min(oldClose,P(pc.cap));if(r.rs==="infty"&&s==="5/4")oldClose=min(oldClose,P(".141037699621"));if(r.rs==="infty"&&s==="3/2")oldClose=min(oldClose,P(".732574000884"));
function derive(kg,baseG){let near={cap:oldClose,d:null},far={cap:min(kepler(kg),min(q(1),D(baseG,a3))),d:null};for(let c of cache){let w=S(A(u,M(c.v,S(a3,c.y))),c.u),num=S(A(B,M(c.v,S(baseG,c.y))),c.u);check(num[0]>=0n,"reserve");if(w[0]<=0n)continue;let cand={cap:D(num,w),d:c.d,w,n:num,v:c.v};if(cmp(c.d,a)<0n&&cmp(cand.cap,far.cap)<0n)far=cand;if(cmp(c.d,a)>0n&&cmp(cand.cap,near.cap)<0n)near=cand;}return{near,far}}
let x=derive(k1,G),x8=derive(k1,q(8)),y=derive(k0,G),y8=derive(k0,q(8)),actual=full[i][j],early=initial[i][j],h=har[i*sel.cutoffs.length+j];
for(let [a,b] of [[actual,k1],[early,k0]]){check(a.keplerOK===b,"kepler guard");check(eq(P(a.mark),m)&&eq(P(a.mark8),m8)&&eq(P(a.kepler),kepler(b))&&eq(P(a.C),C)&&eq(P(a.B),B)&&eq(P(a.G),G)&&eq(P(a.K),K)&&eq(P(a.oldClose),oldClose)&&eq(P(a.oldFar),min(m,kepler(b))),"baseline")}
function chk(o,v){for(let [k,w]of Object.entries(o)){if(w===null)check(v[k]===null,"null");else eqs(w,v[k],"row "+k)}}
chk(x.near,actual.close);chk(x.far,actual.far);chk(x8.near,actual.close8);chk(x8.far,actual.far8);chk(y.near,early.close);chk(y.far,early.far);chk(y8.near,early.close8);chk(y8.far,early.far8);
if(x.far.d){check(actual.joint.length===3,"joint");for(let i=0;i<3;i++)eqs(D(aq[i],x.far.w),actual.joint[i].coefficient,"joint")}else check(actual.joint.length===0,"no joint");
let hfar=min(m,kepler(k1)),hnear=min(oldClose,M(a,P(p.upper))),fd=null,nd=null;for(let i=25;i<=250;i++){let d=q(i,100),v=D(q(1,3),pow(d,4)),w=S(A(D(q(1),a),M(v,S(a3,pow(d,3)))),D(q(1),d)),n=S(A(P(p.upper),M(v,S(G,pow(d,3)))),D(q(1),d));if(w[0]<=0n||n[0]<0n)continue;let cap=D(n,w);if(cmp(d,a)<0n&&cmp(cap,hfar)<0n){hfar=cap;fd=d}if(cmp(d,a)>0n&&cmp(cap,hnear)<0n){hnear=cap;nd=d}}
eqs(hfar,h.far,"harm far");eqs(hnear,h.near,"harm near");check((fd?str(fd):null)===h.far_d&&(nd?str(nd):null)===h.near_d,"harm selected");let win=cmp(x.far.cap,hfar)<0n,nwin=cmp(x.near.cap,hnear)<0n;check(win===h.newFarStrict&&nwin===h.newCloseStrict,"flags");if(win){counts.farWins++;out.push({rs:r.rs,a:s,far:str(x.far.cap),baseline:str(hfar)})}else counts.farNonwins++;if(nwin)counts.nearWins++;else counts.nearNonwins++;if(Nsite&&cmp(y.far.cap,min(m,kepler(k0)))<0n&&cmp(x.far.cap,min(m,kepler(k1)))>=0n)counts.initialComparatorFalseWins++;
}}
return {counts,out};}

// Call independent(inputs,priorRows,selection,[7 final row arrays],[7 initial row arrays],harmonic-control rows).
