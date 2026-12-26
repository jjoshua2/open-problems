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

function independent(sel,shapes,old){
 const O=q(0),I=q(1),scale=10n**12n;
 // independently expand alternating integrated Taylor at 64 terms and bound exp(-x²) likewise.
 const sqrtPiL=q(177245385090551602729816748334114518n,10n**35n),sqrtPiU=A(sqrtPiL,q(1,10n**35n));
 ck(cmp(pow(sqrtPiL,2),pi[0])<0n&&cmp(pow(sqrtPiU,2),pi[1])>0n,"pi bracket");
 const factorial=n=>{let v=1n;for(let j=2;j<=n;j++)v*=BigInt(j);return v;};
 function altW(z,x){
 if(cmp(x,P("1.905"))>0n)return O;
 let t=pow(x,2),h=O;for(let j=0;j<z.u.length;j++){let k=2*j+1,L=O;for(let i=0;i<=k;i++)L=A(L,M(q((-2n)**BigInt(i)*comb(k,i),factorial(i)),pow(t,i)));h=A(h,M(P(z.u[j]),L));}
 let erL=O,exL=O;for(let j=0;j<64;j++){let v=M(q(j%2?-1:1,factorial(j)),pow(t,j));exL=A(exL,v);erL=A(erL,D(M(v,x),q(2*j+1)));}
 let next=M(q(1,factorial(64)),pow(t,64)),exU=A(exL,next),erU=A(erL,D(M(next,x),q(129)));
 let w=S(D(S(I,D(M(q(2),erU),sqrtPiL)),x),N(M(h,cmp(h,O)>=0n?exL:exU)));return max(O,w);
 }
 function test(x,m,g,B,r,K,c,d,use){
 let b0=S(B,M(d,x)),Pmax=S(I,x);
 if(use){let reserve=S(b0,D(K,r));if(cmp(reserve,O)<0n)return false;if(cmp(c,O)>0n)Pmax=min(Pmax,D(reserve,c));}
 if(cmp(Pmax,O)<0n)return false;
 if(cmp(M(m,Pmax),x)>=0n)return true;
 let a=M(q(8),M(pow(g,2),r)),C=S(pow(x,2),M(a,M(b0,x))),A2=A(pow(m,2),M(a,c)),B2=N(A(M(q(2),M(m,x)),M(a,S(b0,M(c,x)))));
 // quadratic minimum nonpositive iff one endpoint nonpositive or interior vertex with discriminant nonnegative.
 if(cmp(C,O)<=0n||cmp(A(A(M(A2,pow(Pmax,2)),M(B2,Pmax)),C),O)<=0n)return true;
 return cmp(B2,O)<0n&&cmp(N(B2),M(q(2),M(A2,Pmax)))<0n&&cmp(pow(B2,2),M(q(4),M(A2,C)))>=0n;
 }
 let n=0,wchecks=0,rows=[];for(let row of old.out.rows){let meta=sel.rows.find(y=>y.id===row.id),a=P(row.a),b=P(row.b),m=D(S(pow(b,2),pow(a,2)),pow(a,2)),g=D(S(pow(b,2),pow(a,2)),M(q(2),a));ck(cmp(m,P(row.m))===0n&&cmp(g,P(row.G))===0n,"geometry");
 // independent squared injectivity test: 4b² <2 pi N/sqrt3, square positive quantities
 ck(cmp(M(q(12),pow(b,4)),M(q(meta.N*meta.N),pow(pi[0],2)))<0n,"injectivity");
 for(let f of row.forms){let z=shapes.find(y=>y.name===f.shape),B=A(P(meta.U),P(z.C)),K=P(meta.K),r=P(meta.rs);ck(cmp(B,P(f.B))===0n,"budget");
 for(let [x,w] of [[a,P(f.wp)],[b,P(f.wq)]]){ck(cmp(altW(z,x),w)>=0n,"outward w");wchecks++;}
 for(let use of [false,true]){let c=use?D(P(f.wp),q(2)):O,d=use?D(P(f.wq),q(2)):O,x=P(use?f.joint:f.kinetic),lo=cmp(x,I)===0n?x:S(x,q(1,scale));ck(test(lo,m,g,B,r,K,c,d,use),"lo");if(cmp(x,I)<0n)ck(!test(x,m,g,B,r,K,c,d,use),"hi");n++;}
 }
 let jt=row.forms.map(x=>P(x.joint)).reduce(min),kt=row.forms.map(x=>P(x.kinetic)).reduce(min);ck(cmp(jt,P(row.final))===0n&&cmp(kt,P(row.kinetic))===0n&&cmp(min(I,D(jt,q(9,10))),P(row.atLeast90Cap))===0n,"joint and event");rows.push({id:row.id,center:row.center,delta:row.delta,final:str(jt),strict:cmp(jt,I)<0n,gain:cmp(jt,kt)<0n});}
 return {endpointChecks:n,wchecks,rows,strict:rows.filter(x=>x.strict).length,gains:rows.filter(x=>x.gain).length};}
