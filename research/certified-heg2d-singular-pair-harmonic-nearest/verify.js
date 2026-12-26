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
function certify(shape,grid){
 let H=Hpoly(shape.u), CexactUpper=S(M(q(2),ci[1]),sum(shape.u.map(P))),C=P(shape.C);ck(cmp(CexactUpper,C)<=0n,'cost outward');
 let maxS=grid.reduce((a,b)=>cmp(P(a.b),P(b.b))>0n?a:b).b,mono=certMonotone(H,P(maxS),shape.firstRootLo);
 let cache=new Map();function evalG(s){let key=str(s);if(!cache.has(key))cache.set(key,Glo(H,s));return cache.get(key);}
 let cuts=grid.map(g=>{
  let b=P(g.b),lam=P(g.lambda),G=evalG(b);ck(cmp(G,q(0))>0n,'positive endpoint');
  // adaptive exact monotonic rectangle cert λ(1−s/b); right G lower, left affine upper
  let cells=0,stack=[[q(0),b]],margin=null;
  while(stack.length){let [l,r]=stack.pop(),gl=evalG(r),rhs=M(lam,S(q(1),D(l,b))),d=S(gl,rhs);cells++;
   if(cmp(d,q(0))>=0n){margin=margin===null?d:min(d,margin);continue;}
   ck(cells<10000,'minorant budget '+shape.name+' '+g.b);let m=D(A(l,r),q(2));stack.push([l,m],[m,r]);
  }
  return {b:str(b),lambda:str(lam),Glo:str(low(G)),cells,minMargin:str(low(margin,10n**25n))};
 });
 return {shape:shape.name,C:shape.C,monotonicity:mono,firstRootLo:shape.firstRootLo,cuts};
}

const val=x=>Number(x[0])/Number(x[1]);
function recipCount(meta,b){let N0=meta.n,lattice=meta.lattice,den=lattice==='square'?[q(1),q(1)]:sqrtI(q(3));
 ck(['square','triangular'].includes(lattice),'lattice');
 let c0=lattice==='square'?D(pi[0],q(N0)):D(M(q(2),pi[0]),M(den[1],q(N0))),c1=lattice==='square'?D(pi[1],q(N0)):D(M(q(2),pi[1]),M(den[0],q(N0)));
 // |q|²/4 = c times square norm or triangular norm m²+n²-mn.
 let count=0,edge=pow(b,2);ck(cmp(M(c0,q(17*17,2)),edge)>0n,'reciprocal enumeration complete');
 for(let m=-16;m<=16;m++)for(let n=-16;n<=16;n++){if(!m&&!n)continue;let r=m*m+n*n-(lattice==='triangular'?m*n:0);let lo=M(q(r),c0),hi=M(q(r),c1);
  if(cmp(hi,edge)<=0n)count++;else ck(cmp(lo,edge)>0n,'reciprocal cutoff ambiguous');
 }
 return count;
}
function eq(a,b){return cmp(a,b)===0n;}
function evaluate(input,certs){
 let gridCut=input.cutoff.map(P),direct=certs.map((shape,i)=>{let H=Hpoly(input.shapes[i].shape.u);return {shape:shape.shape,C:shape.C,cuts:gridCut.map(b=>({b:str(b),G:str(low(Glo(H,b),10n**23n))}))};});
 let scenarios=[...input.finite.map(row=>({...row,kind:'finite',meta:input.sources.find(s=>s.id===row.id)})),...input.tdl.map(row=>({...row,kind:'compatible triangular TDL'})),{kind:'dilute',c:'1106102586708/1000000000000'}];
 let rows=scenarios.map(row=>{
  let c=P(row.c);let harmonic=certs.map(s=>{
   let C0=P(s.C),slack=S(C0,c);ck(cmp(slack,q(0))>0n,'positive slack');
   let analytic={C:s.C,b:str(D(q(1),C0)),lambda:'1/1',hinge:str(M(q(2),slack)),upper:str(A(C0,M(q(2),slack)))},best=analytic;
   let candidates=s.cuts.map(z=>{let lam=P(z.lambda),b=P(z.b),hinge=D(M(q(2),slack),lam),upper=A(D(q(1),b),hinge);
    let r={C:s.C,b:z.b,lambda:z.lambda,hinge:str(hinge),upper:str(upper)};if(cmp(upper,P(best.upper))<0n)best=r;return r;
   });return {shape:s.shape,analytic,best,candidates,strict:cmp(P(best.upper),P(analytic.upper))<0n};
  });
  let best=harmonic.reduce((a,b)=>cmp(P(a.best.upper),P(b.best.upper))<=0n?a:b);
  let harmonicLower=D(q(1),P(best.best.upper));
  let kinetic=null,hardy=null,tag=null,maxSpec=null;
  if(row.kind==='finite'){
    let U=P(row.U),rs=P(row.rs),C0=P(certs[1].C);kinetic=M(rs,A(U,C0));ck(cmp(kinetic,q(0))>0n,'kinetic upper actual');
    // min period injective for b≤1 (sqrt(πN) square; sqrt(2πN/sqrt3) triangle)
    let meta=row.meta,N0=meta.n;ck(meta.params.N_up+meta.params.N_dn===N0&&meta.boundary==='P'&&meta.params.twist==='Gamma','finite source');
    let shortest2=meta.lattice==='square'?M(pi[0],q(N0)):D(M(pi[0],q(2*N0)),sqrtI(q(3))[1]);
    ck(cmp(shortest2,q(4))>0n,'injective b≤1');
    maxSpec=Math.max(meta.params.N_up,meta.params.N_dn);hardy=M(q(2*(maxSpec-1)),kinetic);
  }
  let cutRows=gridCut.map((b,j)=>{
   let forms=direct.map(s=>{let z=s.cuts[j];ck(eq(P(z.b),b)&&cmp(P(z.G),q(0))>0n,'G endpoint');let bound=D(M(q(2),S(P(s.C),c)),P(z.G));return {shape:s.shape,G:z.G,upper:str(bound),countBound:str(M(b,bound))};});
   let selected=forms.reduce((a,b)=>cmp(P(a.upper),P(b.upper))<=0n?a:b),base=P(selected.upper);
   let hCap=hardy?M(b,hardy):null,Mcap=hCap?M(b,hCap):null, hStrict=hCap?cmp(hCap,base)<0n:false;
   let count=hardy?recipCount(row.meta,b):null;
   let prior=row.kind==='finite'?input.old.finite.find(z=>z.id===row.id):row.kind==='compatible triangular TDL'?input.old.tdl.find(z=>eq(P(z.rs),P(row.rs))&&z.pol===row.pol):null;
   let pr=(row.kind==='dilute'?input.old.asymptotic:prior?.caps||[]).find(z=>eq(P(z.b),b));
   return {b:str(b),forms,selected,reciprocalModes:count,priorCount:pr?.cap||null,priorJoint:pr?.dual||null,countStrict:pr?cmp(P(selected.countBound),P(pr.cap))<0n:false,jointStrict:pr?cmp(P(selected.countBound),P(pr.dual))<0n:false,hardySameSpinCap:hCap?str(hCap):null,hardySameSpinCount:Mcap?str(Mcap):null,hardyStrict:hStrict,fullyPolarized:row.kind==='finite'&&Math.min(row.meta.params.N_up,row.meta.params.N_dn)===0};
  });
  return {id:row.id||null,kind:row.kind,rs:row.rs||null,pol:row.pol??null,c:row.c,kineticUpper:kinetic?str(kinetic):null,hardyInverse2:hardy?str(hardy):null,harmonic,selected:best.shape,harmonicUpper:best.best.upper,harmonicLower:str(harmonicLower),hingeBest:best.best,cutRows};
 });
 let dilute=rows.find(x=>x.kind==='dilute'),triA=sqrtI(D(M(q(2),pi[1]),sqrtI(q(3))[0]))[1],ratio=D(P(dilute.harmonicLower),triA);ck(cmp(ratio,q(997,1000))>0n,'illustration ratio');
 return {direct,rows,diluteHarmonicToTriangularRatioLower:str(ratio)};
}
function replay(I){let cert=I.shapes.map(z=>certify(z.shape,z.grid));return {cert,...evaluate(I,cert)};}
if(typeof require!=='undefined'&&require.main===module){let fs=require('fs'),I=JSON.parse(fs.readFileSync(process.argv[2]||'inputs.json')),O=replay(I);if(process.argv[3])ck(JSON.stringify(O)===JSON.stringify(JSON.parse(fs.readFileSync(process.argv[3]))),'exact row match');console.log(JSON.stringify(O,null,2));}
