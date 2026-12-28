
function pair(s,A,Q){
 let {R,F,U,add,scale,mul,P,C,musq,exp}=s,L=51,B=1000000n,X=A.map(r=>r.map(BigInt)),Z=Q.map(r=>r.map(BigInt)),normQ=2n*Z.reduce((a,r)=>a+r.reduce((b,x)=>b+x*x,0n),0n);
 if(normQ<=0n||Z.some((r,i)=>r.some((x,j)=>x!==Z[j][i])))throw Error("Q");
 let stat=scale(musq,-1n,4n);
 for(let i=0;i<L;i++)for(let j=0;j<L;j++){let x=0n;for(let k=0;k<L;k++)x+=X[k][i]*X[k][j];x-=B*X[j][i];stat=add(stat,scale(C[i][j],x,B*B))}
 let H00=stat.slice(),H01=[0n,0n],H11=add(scale(stat,normQ),[2n*normQ*R,2n*normQ*R]),rows=[];
 for(let j=0;j<L-1;j++){let d=X.map(r=>r[j+1]-r[j]),d2=d.reduce((a,x)=>a+x*x,0n),v=Z.map(r=>r.reduce((a,x,i)=>a+x*d[i],0n)),p=d.reduce((a,x,i)=>a+x*v[i],0n),u=v.reduce((a,x)=>a+x*x,0n),W=normQ*B**4n-4n*u*B*B+p*p,e=exp(d2,2n*B*B),c=scale(mul(P[j][j+1],e),-2n),h0=c,h1=scale(c,p,B*B),h2=scale(c,W,B**4n);H00=add(H00,h0);H01=add(H01,h1);H11=add(H11,h2);rows.push({j,d2,p,u,W,e,c,h0,h1,h2})}
 let a=Number(H00[0]+H00[1])/2/Number(R),b=Number(H01[0]+H01[1])/2/Number(R)/Math.sqrt(Number(normQ)),c=Number(H11[0]+H11[1])/2/Number(R)/Number(normQ),l=(a+c)/2-Math.hypot((a-c)/2,b),v=-b/(c-l),q=[10n**18n,BigInt(Math.round(v/Math.sqrt(Number(normQ))*1e18))],norm=q[0]**2n+q[1]**2n*normQ,num=add(add(scale(H00,q[0]**2n),scale(H01,2n*q[0]*q[1])),scale(H11,q[1]**2n)),T=10n**12n,E=[F(num[0]*T,R*norm),U(num[1]*T,R*norm)],base=[F(H00[0]*T,R),U(H00[1]*T,R)];
 return {Q,normQ,stat,H:[H00,H01,H11],rows,q,norm,num,E,base};
}

function runWeak(q){
let s=setup(),e=exactSetup(),A=q.find(x=>x.label==="nonlocal3").Q, L=s.L, z=()=>Array.from({length:L},()=>Array(L).fill(0)),rows=[],C=z();
for(let j=0;j<L-1;j++){let d=A.map(r=>(r[j+1]-r[j])/1e6),w=2*s.P[j][j+1]*Math.exp(-d.reduce((a,x)=>a+x*x,0)/2);rows.push({d,w});for(let i=0;i<L;i++)for(let k=0;k<L;k++)C[i][k]+=w*d[i]*d[k]}
function op(Q){let out=Q.map(r=>r.map(x=>2*x));for(let {d,w}of rows){let v=Q.map(r=>r.reduce((a,x,i)=>a+x*d[i],0)),tr=d.reduce((a,x,i)=>a+x*v[i],0);for(let i=0;i<L;i++)for(let j=0;j<L;j++)out[i][j]+=w*(v[i]*d[j]+d[i]*v[j]-.5*tr*d[i]*d[j])}return out}
const dot=(A,B)=>A.reduce((s,r,i)=>s+r.reduce((t,x,j)=>t+x*B[i][j],0),0),mix=(A,B,k)=>A.map((r,i)=>r.map((x,j)=>x+k*B[i][j])),round=Q=>{let max=Math.max(...Q.flat().map(Math.abs));if(!(max>0))throw Error("round");return Q.map((r,i)=>r.map((x,j)=>Math.round((x+Q[j][i])/(2*max)*1e6)))};
let X=z(),R=C,D=C,rr=dot(R,R),cg=[];for(let it=0;it<12;it++){if(rr===0)break;let W=op(D),curv=dot(D,W);if(!Number.isFinite(curv)||!(curv>0))throw Error("bad curvature");let a=rr/curv;X=mix(X,D,a);R=mix(R,W,-a);let nr=dot(R,R),b=nr/rr;cg.push({it,rr,curv,a,nr,b});D=mix(R,D,b);rr=nr}
let raw=round(C),pre=round(X),diag=raw.map((r,i)=>r.map((x,j)=>i===j?x:0)),arms={raw:pair(e,A,raw),pre:pair(e,A,pre),diag:pair(e,A,diag)};
for(let arm of Object.values(arms)){let [aa,bb,cc]=arm.H,base=arm.E[1],T=10n**12n,RR=e.R,L=base-1n;const check=L=>{let d0=aa[0]*T-L*RR,d1=cc[0]*T-L*RR*arm.normQ,B=bb[0]**2n>bb[1]**2n?bb[0]**2n:bb[1]**2n;return d0>0n&&d1>0n&&d0*d1>B*T*T};if(!check(L))L--;if(!check(L))throw Error("finite span lower");arm.spanLower=L;arm.psd=true}
return {cg,arms,A};}