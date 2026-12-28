const rows=(function(){
// R10 heldout antisymmetric compact dipole certificate, exact directed arithmetic
const Q=10n**80n;
const fl=(a,b)=>{if(b<0n){a=-a;b=-b}let q=a/b;return a<0n&&a%b!==0n?q-1n:q},ceil=(a,b)=>-fl(-a,b);
const I=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);return [fl(a*Q,b),ceil(a*Q,b)]};
const A=(a,b)=>[a[0]+b[0],a[1]+b[1]],N=a=>[-a[1],-a[0]],S=(a,b)=>A(a,N(b)),M=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return [fl(p.reduce((x,y)=>x<y?x:y),Q),ceil(p.reduce((x,y)=>x>y?x:y),Q)]};
const D=(a,b)=>{if(b[0]<=0n)throw Error("positive denominator");let p=a.flatMap(x=>b.map(y=>[fl(x*Q,y),ceil(x*Q,y)]));return [p.map(x=>x[0]).reduce((x,y)=>x<y?x:y),p.map(x=>x[1]).reduce((x,y)=>x>y?x:y)]};
const P=(a,k)=>{let v=I(1);while(k--)v=M(v,a);return v},sum=x=>x.reduce(A,I(0)),fac=n=>{let z=1n;for(let i=2n;i<=BigInt(n);i++)z*=i;return z};
const expm=(n)=>{ // positive exp(n/64) Taylor 220 terms, geometric upper tail, invert and square 6x
 let t=I(1),v=t;for(let j=1;j<=220;j++){t=M(t,I(n,64*j));v=A(v,t)}let next=M(t,I(n,64*221));v=[v[0],A(v,M(next,I(2)))[1]];let e=D(I(1),v);for(let i=0;i<6;i++)e=M(e,e);return e};
const R=10n,L=I(R,2),e=expm(10),c=I(41,100),e2=M(e,e);
const mom=k=>{let sum=I(1),t=I(1);for(let j=1;j<=k+2;j++){t=M(t,I(R,j));sum=A(sum,t)}let z=S(I(1),M(e,sum));return M(I(fac(k+2),2n**BigInt(k+1)),z)};
const f=[[0,I(1)],[1,I(1,4)],[9,N(P(D(I(1),L),9))],[10,N(M(I(1,4),P(D(I(1),L),9)))]],fp=f.filter(x=>x[0]).map(([k,a])=>[k-1,M(I(k),a)]);
const dot=(f,g,k)=>sum(f.flatMap(([i,a])=>g.map(([j,b])=>M(M(a,b),mom(i+j+k)))));
const m=M(I(1,3),dot(f,f,2)),u=M(I(1,3),dot(f,[[0,I(1)]],2)),v=M(I(1,15),dot(f,f,4)),t=M(I(1,6),sum([M(I(3),dot(f,f,0)),M(I(2),dot(f,fp,1)),dot(fp,fp,2)]));
const ov=M(e,I(3n+3n*R+R*R,3)),K=M(e,I(1n+R)),SS=M(ov,ov);
const W0=M(e2,I(-(4n*R**3n+18n*R*R-15n*R-24n),24n*R));
const cmax=M(M(I(4n,R**3n),c),P(M(L,A(I(1),M(L,I(1,4)))),2));
const diag=A(W0,sum([N(M(I(12n,R**6n),M(c,P(u,2)))),M(I(12n,R**6n),M(P(c,2),M(m,t))),M(I(216n,R**11n),M(P(c,2),P(v,2)))]));
const norm=A(I(1),M(I(6n,R**6n),M(P(c,2),P(m,2))));
const sk2=M(I(2),M(ov,K)),crossAbs=M(cmax,A(sk2,M(A(I(1,R),I(2)),SS)));
const exchLower=N(A(sk2,M(I(2),crossAbs)));
const numUpper=S(diag,exchLower),denUpper=A(norm,M(A(I(1),M(I(2),cmax)),SS));
const denLower=S(norm,M(A(I(1),M(I(2),cmax)),SS));
if(denLower[0]<=0n||W0[1]>=0n)throw Error("gates");
const finalUp=ceil(numUpper[1]*Q,numUpper[1]<0n?denUpper[1]:denLower[0]),controlNum=A(W0,sk2); // bare exact exchange e-e>=0; control upper positive
const control=ceil(controlNum[1]*Q,S(I(1),SS)[0]);
if(controlNum[0]<=0n)throw Error("control expected nonwin");
const tick=10n**65n;
const render=a=>a.map(x=>x.toString()),field={R:R.toString(),scale:Q.toString(),f:f.map(([k,a])=>[k,render(a)]),m:render(m),u:render(u),v:render(v),t:render(t),exp10:render(e),S:render(ov),K:render(K),W0:render(W0),C:render(cmax),norm:render(norm),directShiftNumerator:render(diag),baseExchangeNegativeCap:render(sk2),mixedExchangeAbsoluteCap:render(crossAbs),exchangeLower:render(exchLower),antisymShiftNumeratorUpper:render(numUpper),antisymNormUpper:render(denUpper),antisymNormLower:render(denLower),tripletShiftUpperFemtoHa:ceil(finalUp,tick).toString(),tripletTotalUpperFemtoHa:(-(10n**15n)+ceil(finalUp,tick)).toString(),controlUpperShiftFemtoHa:ceil(control,tick).toString(),groundLowerFemtoHa:'-1000045900315000',gapUpperFemtoHa:((-(10n**15n)+ceil(finalUp,tick))-(-1000045900315000n)).toString(),targetPass:finalUp<=I(-1,10n**6n)[0],strictBindingPass:finalUp<0n,materialGapPass:finalUp<=I(-443107,10n**12n)[0]};
return field;
})(); console.log(JSON.stringify(rows,null,2));
