function selectiveCross(pair) {
const gcd=(a,b)=>{a=a<0n?-a:a;while(b){let c=a%b;a=b;b=c}return a},f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("den");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},A=(x,y)=>f(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),S=(x,y)=>A(x,[-y[0],y[1]]),M=(x,y)=>f(x[0]*y[0],x[1]*y[1]),D=(x,y)=>f(x[0]*y[1],x[1]*y[0]),pow=(x,n)=>f(x[0]**BigInt(n),x[1]**BigInt(n)),str=x=>x.join("/"),sum=a=>a.reduce(A,f(0)),F=[1n];for(let n=1;n<=80;n++)F[n]=F[n-1]*BigInt(n);
const binom=(n,k)=>F[n]/(F[k]*F[n-k]),I=(n,a)=>D(f(F[n]),pow(a,n+1)),plus=(a,b)=>a.map((x,i)=>x+b[i]),unit=i=>Array.from({length:3},(_,j)=>i===j?1:0),mono=(k,c=1)=>({k,c:f(c)}),p0=[mono([0,0,0])],p1=[0,1,2].map(j=>[mono(unit(j))]),p2=[[mono([1,1,0])],[mono([1,0,1])],[mono([0,1,1])],[mono([2,0,0]),mono([0,2,0],-1)],[mono([0,0,2],2),mono([2,0,0],-1),mono([0,2,0],-1)]],p3=[[mono([1,1,1])],...Array.from({length:3},(_,i)=>{let j=(i+1)%3,k=(i+2)%3;return [mono(plus(unit(i),plus(unit(j),unit(j)))),mono(plus(unit(i),plus(unit(k),unit(k))),-1)]}),...Array.from({length:3},(_,i)=>{let j=(i+1)%3,k=(i+2)%3;return [mono(plus(unit(i),plus(unit(i),unit(i))),2),mono(plus(unit(i),plus(unit(j),unit(j))),-3),mono(plus(unit(i),plus(unit(k),unit(k))),-3)]})],ang=[ [p0],p1,p2,p3 ];
function sphere(k){if(k.some(x=>x%2))return f(0);let j=k.reduce((x,y)=>x+y,0)/2,n=k.map(x=>x/2);return f(n.reduce((x,y)=>x*F[2*y]/F[y],1n)*F[j]*2n**BigInt(j),F[2*j+1]*2n**BigInt(j));}
 // use explicit factorial ratio product, not sequential division.
function moment(k){if(k.some(x=>x%2))return f(0);let n=k.map(x=>x/2),j=n.reduce((x,y)=>x+y,0);return f(n.reduce((s,x)=>s*F[2*x],1n)*F[j],n.reduce((s,x)=>s*F[x],1n)*F[2*j+1]);}
function angmat(a,b){return sum(a.flatMap(x=>b.map(y=>M(M(x.c,y.c),moment(plus(x.k,y.k))))))}
function harmonic(p,l){let m=new Map;for(let x of p){if(x.k.reduce((a,b)=>a+b,0)!==l)throw Error("not homogeneous");for(let j=0;j<3;j++)if(x.k[j]>=2){let k=x.k.slice();k[j]-=2;let key=k.join(),v=M(x.c,f(x.k[j]*(x.k[j]-1)));m.set(key,A(m.get(key)||f(0),v))}}if([...m.values()].some(x=>x[0]))throw Error("Laplacian");}
ang.forEach((row,l)=>row.forEach(x=>harmonic(x,l)));
const scales=[[1],[1,1],[9,f(3,2),1],[48,8,2,1],[1,1,1]];
let orbit=[];for(let n=1;n<=5;n++)for(let l=0;l<Math.min(n,n===5?3:4);l++){
let k0=Array(l).fill(f(0)),z=scales[n-1][l],scale=Array.isArray(z)?z:f(z);for(let j=0;j<n-l;j++){let coef=M(f((j%2?-1n:1n)*binom(n+l,n-l-1-j),F[j]),pow(f(2,n),j));k0.push(M(coef,scale))}
for(let j=0;j<=k0.length;j++){let x=k0[j]||f(0),prev=k0[j-1]||f(0);if(A(M(f(n*(j*(j+1)-l*(l+1))),x),M(f(2*n-2*j),prev))[0])throw Error("radial recurrence")}
for(let p of ang[l])orbit.push({n,l,p,k:k0,b:f(1,n)});
}
if(orbit.length!==39)throw Error("orbits");
function radprod(a,b){let c=Array(a.k.length+b.k.length-1).fill(f(0));for(let i=0;i<a.k.length;i++)for(let j=0;j<b.k.length;j++)c[i+j]=A(c[i+j],M(a.k[i],b.k[j]));return {c,b:A(a.b,b.b)}}
function radmat(a,b){let z=radprod(a,b);return sum(z.c.map((x,j)=>M(x,I(j+2,z.b))))}
let norm=orbit.map(a=>M(radmat(a,a),angmat(a.p,a.p))),orth=0;
for(let a=0;a<orbit.length;a++)for(let b=0;b<a;b++){let x=orbit[a],y=orbit[b];if(M(radmat(x,y),angmat(x.p,y.p))[0])throw Error("orth");orth++}
const lc=[[[0,f(1)]],[[1,f(1)]],[[2,f(3,2)],[0,f(-1,2)]],[[3,f(5,2)],[1,f(-3,2)]]],cache=new Map;
function monOrdered(P,Q,a,b){ // r inside s: ∫_0∞ s^Q e^-bs ∫_0^s r^P e^-ar dr
 if(P<0||Q<0)throw Error("negative radial power");let key=[P,Q,a.join("/"),b.join("/")].join("|");if(cache.has(key))return cache.get(key);
 let total=I(Q,b);for(let j=0;j<=P;j++)total=S(total,M(D(pow(a,j),f(F[j])),I(Q+j,A(a,b))));
 total=M(I(P,a),total);cache.set(key,total);return total;
}
function radialOrdered(a,b,l,p){let result=f(0);
 for(let i=0;i<a.k.length;i++)for(let j=0;j<b.k.length;j++){if(!a.k[i][0]||!b.k[j][0])continue;let base=M(a.k[i],b.k[j]),aa=A(a.b,f(1)),bb=A(b.b,f(1));
 if(p===-1){result=A(result,M(base,D(monOrdered(i+2+l,j+1-l,aa,bb),f(2*l+1))));continue;}
 // Funk-Hecke angular integral: 1/2∫_{-1}^1 P_l(x) u^p dx. Substitute u, expand (r²+s²−u²)^m/(2rs)^m.
 for(let [m,w] of lc[l])for(let a0=0;a0<=m;a0++)for(let b0=0;b0<=m-a0;b0++){let c=m-a0-b0,h=p+2+2*c,coef=M(w,f((c%2?-1n:1n)*F[m],F[a0]*F[b0]*F[c]*2n**BigInt(m+1)*BigInt(h)));
 for(let v=1;v<=h;v+=2){let P=i+1-m+2*a0+v,Q=j+1-m+2*b0+h-v,n=M(coef,f(2n*binom(h,v)));result=A(result,M(base,M(n,monOrdered(P,Q,aa,bb))))}}
 }return result;
}
function element(x,y,p){let a=orbit[x],b=orbit[y];if(a.l!==b.l)return f(0);let angular=angmat(a.p,b.p);if(!angular[0])return f(0);return M(angular,A(radialOrdered(a,b,a.l,p),radialOrdered(b,a,a.l,p)))}
let pairs=[];for(let a=0;a<14;a++)for(let b=14;b<39;b++)pairs.push([a,b]);let overlaps={};for(let p of [-1,1,2,3])overlaps[p]=pairs.map(([a,b])=>str(element(a,b,p)));
let chi=pair.pairs.map(([a,b])=>str(element(a,b,-1))),G=pair.pairs.map(([a,b])=>str(M(norm[a],norm[b])));
return {norm:norm.map(str),pairs,overlaps,chi,G,orth,cache:cache.size};
}
function alternateProjection(pair,old,cross,alt){
const gcd=(a,b)=>{a=a<0n?-a:a;while(b){let c=a%b;a=b;b=c}return a},q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error("zero");let g=gcd(a,b);return[a/g,b/g]},P=s=>q(...s.split("/")),A=(x,y)=>q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),S=(x,y)=>A(x,[-y[0],y[1]]),M=(x,y)=>q(x[0]*y[0],x[1]*y[1]),D=(x,y)=>q(x[0]*y[1],x[1]*y[0]),sum=a=>a.reduce(A,q(0)),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],sq=x=>M(x,x),str=x=>x.join("/"),F=(a,b)=>a/b-(a<0n&&a%b?1n:0n),C=(a,b)=>-F(-a,b),tick=x=>[F(x[0]*10n**12n,x[1]),C(x[0]*10n**12n,x[1])].map(String);
const w=Array(228).fill(q(0));old[1].idx.forEach((j,i)=>w[j]=P(old[1].q[i]));let G=pair.G.map(P),mat=pair.D.map(r=>r.map(P)),n=G.length,ci=alt.chi.map(P),norm=alt.norm.map(P);
for(let i=0;i<n;i++){if(!eq(sum(mat[i].map((x,j)=>M(x,w[j]))),i===0?G[0]:q(0)))throw Error("D w");if(!eq(G[i],P(alt.G[i])))throw Error("G");for(let j=0;j<i;j++)if(!eq(mat[i][j],mat[j][i]))throw Error("metric symmetry");}
if(!eq(w[0],P(old[1].diagonal))||!eq(G[0],q(1,16))||!eq(ci[0],q(5,128)))throw Error("core");
let index=new Map(pair.pairs.map((x,i)=>[x.join(),i]));for(let i=0;i<n;i++){let j=index.get(pair.pairs[i].slice().reverse().join());if(j===undefined||!eq(w[i],w[j]))throw Error("exchange");}
let normF=q(1,24),DnormF=q(5,128),DnormEta=S(DnormF,M(G[0],w[0])),r=D(DnormEta,G[0]),etaNorm=normF,etaRet=q(0);
for(let i=0;i<n;i++){let v=S(ci[i],M(G[i],w[i]));etaNorm=A(etaNorm,S(M(G[i],sq(w[i])),M(q(2),M(w[i],ci[i]))));if(i<196)etaRet=A(etaRet,D(sq(v),G[i]));}
let Q=S(etaNorm,etaRet),q4=q(0),q5=q(0),counts=[0,0];
for(let j=0;j<alt.pairs.length;j++){let [a,b]=alt.pairs[j],g=M(norm[a],norm[b]);for(let [c,d] of [[a,b],[b,a]]){let idx=index.get([c,d].join()),v=P(alt.overlaps[-1][j]);if(idx!==undefined){if(!eq(g,G[idx])||!eq(v,ci[idx]))throw Error("overlap");v=S(v,M(w[idx],G[idx]));}let z=D(sq(v),g);if(b<30){q4=A(q4,z);counts[0]++}else{q5=A(q5,z);counts[1]++}}}
let qR=S(S(Q,q4),q5);if(qR[0]<=0n)throw Error("Q residual");let ratios=[q4,q5,qR,Q].map(x=>D(x,DnormEta)),alpha=q(1,2),beta4=q(5,2),beta5=q(5,2),betaR=q(5);
if(!eq(sum([beta4,beta5,betaR].map(x=>D(q(1),x))),D(S(q(1),alpha),alpha)))throw Error("Cauchy");
let delta5=M(q(3),S(M(alpha,r),M(q(2),M(beta5,ratios[1])))),delta6=M(q(3),S(M(alpha,r),M(q(2),M(betaR,ratios[2])))),u5=A(q(-459,50),M(q(3),w[0])),u6=A(q(-73,8),M(q(3),w[0])),n5=A(u5,delta5),n6=A(u6,delta6);
return {rows:n,counts,exact:{r:str(r),schur:str(DnormEta),normQ:str(Q),norm4:str(q4),norm5:str(q5),normR:str(qR),ratios:ratios.map(str)},ticks:{ratioTicks:ratios.map(tick),n5WitnessImprovementTick:tick(delta5),n5NewWitnessTick:tick(n5),n6OldWitnessTick:tick(u6),n6NewWitnessTick:tick(n6)},negativeControls:{n5Short:S(n5,q(-7492682587325n,10n**12n))[0]<0n,n6Worsens:delta6[0]<0n}};
}
function replaySpatial(){
const f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let x=a<0n?-a:a,y=b;while(y){let t=x%y;x=y;y=t}return[a/x,b/x]},sum=(a,b)=>f(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),minus=(a,b)=>sum(a,[-b[0],b[1]]),str=a=>a.join("/"),fl=(a,b)=>a/b-(a<0n&&a%b?1n:0n),tick=a=>[fl(a[0]*10n**12n,a[1]),-fl(-a[0]*10n**12n,a[1])].map(String);
const U=f(-7992682587325n,10n**12n),H=f(-1,2),goal=minus(U,H),L=f(-7292776419183n,10n**12n);
return [[16,32],[17,24],[20,20],[20,40],[18,30],[15,15]].map(([R,w])=>{
 // product gradient: three one-body gradients times 1/2, pi²≤10
 let loss=f(3n*10n,8n*BigInt(w*w)),outside=minus(minus(L,f(3,R)),loss),inside=sum(goal,loss),margin=minus(outside,goal);
 return {R,w,ball:R+w,imsLoss:str(loss),exteriorFloor:str(outside),exteriorTick:tick(outside),interiorPrerequisite:str(inside),interiorTick:tick(inside),marginTick:tick(margin),passExterior:margin[0]>0n}
})}