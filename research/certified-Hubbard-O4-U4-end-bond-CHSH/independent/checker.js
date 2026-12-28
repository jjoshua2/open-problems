function auditBell(m,s,a){
const assert=(c,msg)=>{if(!c)throw Error(msg)};
const pop=x=>x.toString(2).split("1").length-1;
const B70=Array.from({length:256},(_,i)=>i).filter(x=>pop(x)===4),
B=B70.filter(x=>pop(x&15)===2),lookup=new Map(B.map((x,i)=>[x,i]));
assert(JSON.stringify(B)===JSON.stringify(s.basis)&&B.length===36&&B70.length===70,"basis");
function replace(x,from,to){
if(!(x&(1<<from))||(x&(1<<to)))return null;
let occ=Array.from({length:8},(_,i)=>i).filter(i=>x&(1<<i));occ[occ.indexOf(from)]=to;
let inv=0;for(let i=0;i<occ.length;i++)for(let j=i+1;j<occ.length;j++)if(occ[i]>occ[j])inv++;
return [occ.reduce((y,i)=>y|(1<<i),0),inv%2?-1n:1n];
}
function add(M,x,c){if(!c)return;let n=(M.get(x)||0n)+c;if(n)M.set(x,n);else M.delete(x);}
const Zi=(x,i)=>BigInt(((x>>i)&1)-((x>>(i+4))&1)),pi=(x,i)=>Zi(x,i)**2n;
function hop(x){let out=new Map;add(out,x,4n*BigInt(pop((x&15)&(x>>4))));for(let sigma=0;sigma<2;sigma++)for(let i=0;i<3;i++)for(const [p,q]of [[i,i+1],[i+1,i]]){let z=replace(x,4*sigma+p,4*sigma+q);if(z)add(out,z[0],-z[1]);}return out}
function spinFlip(x,i,dir){let z=dir===1?replace(x,i+4,i):replace(x,i,i+4);return z}
function sp(x){let o=new Map;for(let i=0;i<4;i++){let z=spinFlip(x,i,1);if(z)add(o,z[0],z[1]);}return o}
function spin(x,i,axis){let out=new Map;if(axis==="Z"||axis==="P"){add(out,x,axis==="Z"?Zi(x,i):pi(x,i));return out;}for(const dir of [1,-1]){let z=spinFlip(x,i,dir);if(z)add(out,z[0],z[1]*(axis==="Ybar"?BigInt(dir):1n));}return out}
function comp(f,g,x){let o=new Map;for(const[y,c]of g(x))for(const[z,d]of f(y))add(o,z,c*d);return o}
function eq(a,b){return a.size===b.size&&[...a].every(([k,v])=>b.get(k)===v)}
function plus(a,b){let o=new Map(a);for(let[k,v]of b)add(o,k,v);return o}
const H=B.map(()=>Array(B.length).fill(0n));
let links=0;
for(let [j,x]of B.entries())for(let [y,z]of hop(x)){let i=lookup.get(y);assert(i!=null,"H leakage");H[i][j]+=z;if(y!==x)links++;}
assert(links===144,"links");assert(H.every((r,i)=>r.every((v,j)=>v===BigInt(s.H[i][j]))),"prior H exact");
for(const x of B70)assert(eq(comp(hop,sp,x),comp(sp,hop,x)),"SU2 ladder commute");
for(const x of B70)for(let i=0;i<4;i++){let X=y=>spin(y,i,"X"),Z=y=>spin(y,i,"Z"),P=y=>spin(y,i,"P");assert(eq(comp(X,X,x),P(x))&&eq(comp(Z,Z,x),P(x)),"local involution on spin block");assert(plus(comp(X,Z,x),comp(Z,X,x)).size===0,"local anticommute");for(let j=i+1;j<4;j++)for(const a of ["X","Z","Ybar","P"])for(const b of ["X","Z","Ybar","P"]){let A=y=>spin(y,i,a),B=y=>spin(y,j,b);assert(eq(comp(A,B,x),comp(B,A,x)),"local commuting algebras");}}
const q=m.v.map(BigInt),dot=(p,q)=>p.reduce((s,v,i)=>s+v*q[i],0n),hv=H.map(r=>dot(r,q)),N=dot(q,q),S=dot(q,hv),K=dot(hv,hv);
assert(N===BigInt(m.N)&&S===BigInt(m.H)&&K===BigInt(m.K),"prior N H K");
let sq=new Map;
for(let [j,x] of B.entries())for(const[y,c]of sp(x))add(sq,y,c*q[j]);
assert(sq.size===0,"trial total spin plus");
const T=10n**12n,Btick=BigInt(s.levels[1].L),bound=H.map((r,i)=>r.map((v,j)=>T*v-(i===j?Btick:0n)));let A=bound.map(r=>r.slice()),prev=1n,neg=0,dets=[];
for(let k=0;k<36;k++){let piv=A[k][k];assert(piv!==0n,"inertia zero");if(piv*prev<0n)neg++;dets.push(String(piv));for(let i=k+1;i<36;i++)for(let j=k+1;j<36;j++){let num=A[i][j]*piv-A[i][k]*A[k][j];assert(num%prev===0n,"Bareiss exact");A[i][j]=num/prev;}prev=piv;}
assert(neg===1&&S*T<Btick*N,"simple M0 ground,pole");
const dist=Btick*N-S*T,varNum=N*K-S*S;
assert(dist>0n&&varNum>=0n,"residual");
const F=10n**44n,AUTHOR=10n**30n,scale=F/AUTHOR;
function floor(a,b){assert(b>0n,"den");return a>=0n?a/b:-((-a+b-1n)/b)}
const ceil=(a,b)=>-floor(-a,b),takeMin=a=>a.reduce((a,b)=>a<b?a:b),takeMax=a=>a.reduce((a,b)=>a>b?a:b);
function sqfloor(n){assert(n>=0n,"sqrt");let l=0n,h=1n;while(h*h<=n)h*=2n;while(h-l>1n){let m=(l+h)/2n;if(m*m<=n)l=m;else h=m;}return l;}
function sqrtRatio(a,b){let x=sqfloor(a/b);return [x,x*x*b===a?x:x+1n]}
const err=sqrtRatio(2n*varNum*T*T*F*F,dist*dist)[1],root2=sqrtRatio(2n*F*F,1n);
assert(ceil(err,scale)<=BigInt(a.err)&&err<F,"residual nest");
const ratio=(n,d)=>[floor(F*n,d),ceil(F*n,d)],addI=(a,b)=>[a[0]+b[0],a[1]+b[1]],scaleI=(a,c)=>c>=0n?[a[0]*c,a[1]*c]:[a[1]*c,a[0]*c],
divI=(a,b)=>[takeMin(a.flatMap(x=>b.map(y=>floor(F*x,y)))),takeMax(a.flatMap(x=>b.map(y=>ceil(F*x,y))))],
mulI=(a,b)=>[floor(takeMin(a.flatMap(x=>b.map(y=>x*y))),F),ceil(takeMax(a.flatMap(x=>b.map(y=>x*y))),F)],
absI=a=>a[0]>=0n?a:a[1]<=0n?[-a[1],-a[0]]:[0n,takeMax([-a[0],a[1]])];
function fSing(c){let d=addI([F,F],scaleI(c,-3n));return [floor(d[0],4n),ceil(d[1],4n)]}
function CHSH(c){return mulI(scaleI(root2,2n),absI(c))}
const threshold=fSing(scaleI(divI([F,F],root2),-1n));
function range(n){let [lo,hi]=ratio(n,N);return [lo-2n*err,hi+2n*err]}
const check=(I,A,label)=>{assert(floor(I[0],scale)>=BigInt(A[0])&&ceil(I[1],scale)<=BigInt(A[1]),label+" not enclosed")};
check(threshold,a.threshold,"threshold");
function matrixMoment(i,j,axis){let out=0n,X=x=>spin(x,i,axis),Y=x=>spin(x,j,axis);for(let [k,x]of B.entries())for(const[y,c]of comp(X,Y,x)){let l=lookup.get(y);if(l!=null)out+=q[l]*c*q[k];}return axis==="Ybar"?-out:out;}
// T=((1,0),(1,1)), Q = ((2,-1),(1,2))/sqrt5. Verify Q^TQ=I and Q^T T symmetric PD.
const Q=[[2,-1],[1,2]],Tr=[[1,0],[1,1]],m2=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,x,k)=>s+x*B[k][j],0))),
transpose=A=>A[0].map((_,j)=>A.map(r=>r[j]));
const qtq=m2(transpose(Q),Q),qtr=m2(transpose(Q),Tr);
assert(JSON.stringify(qtq)===JSON.stringify([[5,0],[0,5]])&&qtr[0][1]===qtr[1][0]&&qtr[0][0]>0&&qtr[0][0]*qtr[1][1]-qtr[0][1]**2>0,"free polar");
function freeZ(i,j){if((i%2)===(j%2))return 0n;let x=i%2===0?Q[i/2][(j-1)/2]:Q[j/2][(i-1)/2];return BigInt(x*x)} // |Gij|²=z/20.
const rows=[];
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){let P=0n,C=0n;for(let [k,x] of B.entries()){P+=q[k]**2n*pi(x,i)*pi(x,j);C+=q[k]**2n*Zi(x,i)*Zi(x,j);}
const XX=matrixMoment(i,j,"X"),YY=matrixMoment(i,j,"Ybar");assert(XX===C&&YY===C,"rot isotropic trial");
let b=a.rows.find(x=>x.i===i&&x.j===j);assert(String(P)===b.P&&String(C)===b.C,"moment author");
let p=range(P),C0=range(C);assert(p[0]>0n,"p nonzero");let c=divI(C0,p),f=fSing(c),opt=CHSH(c),unc=CHSH(C0);
check(p,b.p,"p");check(f,b.f,"f");check(opt,b.chsh,"chsh");check(unc,b.unconditional,"unc");
let z=freeZ(i,j),freeP=ratio(25n+z*z,100n),freeC=ratio(-z,10n),freec=divI(freeC,freeP),freef=fSing(freec),freeOpt=CHSH(freec),freeUnc=CHSH(freeC);check(freeP,b.free.p,"free p");check(freef,b.free.f,"free f");check(freeOpt,b.free.chsh,"free chsh");check(freeUnc,b.freeUnconditional,"free unc");
rows.push({i,j,P,C,XX,YY,p,C0,c,f,opt,unc,free:{z,p:freeP,C:freeC,c:freec,f:freef,opt:freeOpt,unc:freeUnc}});
}
const end=rows[0],mid=rows[3],mirror=rows[5],contrast=end.f[0]-mid.f[1],freeContrast=end.free.f[0]-mid.free.f[1],gates={endAbove:end.f[0]>threshold[1]&&mirror.f[0]>threshold[1],midBelow:mid.f[1]<threshold[0],contrast:100n*contrast>=15n*F,freeEndAbove:end.free.f[0]>threshold[1]&&mirror.free.f[0]>threshold[1],freeMidBelow:mid.free.f[1]<threshold[0],freeContrast:100n*freeContrast>=15n*F,uncEnd:end.unc[0]>2n*F&&mirror.unc[0]>2n*F,otherCondBelow:rows.filter(r=>!(r.i===0&&r.j===1)&&!(r.i===2&&r.j===3)).every(r=>r.opt[1]<2n*F),sameWitnessU0Below:rows.every(r=>r.free.unc[1]<2n*F)};
assert(Object.values(gates).every(Boolean),"gates");
const result={F,N,H:S,K,links,trialSinglet:true,fullNwords:B70.length,commutator:true,localAlgebra:true,inertiaAtFirstLower:{Btick,negative:neg,dets},dist,varNum,err,threshold,contrast,freeContrast,rows,gates};
return JSON.parse(JSON.stringify(result,(_,v)=>typeof v==="bigint"?String(v):v));
}