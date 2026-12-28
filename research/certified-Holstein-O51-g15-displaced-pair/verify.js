
function pair(s,A,Q){
 let {R,F,U,add,scale,mul,P,C,musq,exp}=s,L=51,B=1000000n,X=A.map(r=>r.map(BigInt)),Z=Q.map(r=>r.map(BigInt)),normQ=2n*Z.reduce((a,r)=>a+r.reduce((b,x)=>b+x*x,0n),0n);
 if(normQ<=0n||Z.some((r,i)=>r.some((x,j)=>x!==Z[j][i])))throw Error("Q");
 let stat=scale(musq,-9n,4n);
 for(let i=0;i<L;i++)for(let j=0;j<L;j++){let x=0n;for(let k=0;k<L;k++)x+=X[k][i]*X[k][j];x-=3n*B*X[j][i];stat=add(stat,scale(C[i][j],x,B*B))}
 let H00=stat.slice(),H01=[0n,0n],H11=add(scale(stat,normQ),[2n*normQ*R,2n*normQ*R]),rows=[];
 for(let j=0;j<L-1;j++){let d=X.map(r=>r[j+1]-r[j]),d2=d.reduce((a,x)=>a+x*x,0n),v=Z.map(r=>r.reduce((a,x,i)=>a+x*d[i],0n)),p=d.reduce((a,x,i)=>a+x*v[i],0n),u=v.reduce((a,x)=>a+x*x,0n),W=normQ*B**4n-4n*u*B*B+p*p,e=exp(d2,2n*B*B),c=scale(mul(P[j][j+1],e),-2n),h0=c,h1=scale(c,p,B*B),h2=scale(c,W,B**4n);H00=add(H00,h0);H01=add(H01,h1);H11=add(H11,h2);rows.push({j,d2,p,u,W,e,c,h0,h1,h2})}
 let a=Number(H00[0]+H00[1])/2/Number(R),b=Number(H01[0]+H01[1])/2/Number(R)/Math.sqrt(Number(normQ)),c=Number(H11[0]+H11[1])/2/Number(R)/Number(normQ),l=(a+c)/2-Math.hypot((a-c)/2,b),v=-b/(c-l),q=[10n**18n,BigInt(Math.round(v/Math.sqrt(Number(normQ))*1e18))],norm=q[0]**2n+q[1]**2n*normQ,num=add(add(scale(H00,q[0]**2n),scale(H01,2n*q[0]*q[1])),scale(H11,q[1]**2n)),T=10n**12n,E=[F(num[0]*T,R*norm),U(num[1]*T,R*norm)],base=[F(H00[0]*T,R),U(H00[1]*T,R)];
 return {Q,normQ,stat,H:[H00,H01,H11],rows,q,norm,num,E,base};
}
function proposal(s,A){
 let L=s.L,Q=Array.from({length:L},()=>Array(L).fill(0));
 for(let j=0;j<L-1;j++){let d=A.map(r=>(r[j+1]-r[j])/1e6),w=2*s.P[j][j+1]*Math.exp(-d.reduce((a,x)=>a+x*x,0)/2);for(let i=0;i<L;i++)for(let k=0;k<L;k++)Q[i][k]+=w*d[i]*d[k]}
 let max=Math.max(...Q.flat().map(Math.abs));return Q.map((r,i)=>r.map((x,j)=>Math.round((Q[i][j]+Q[j][i])/2/max*1e6)));
}
function runPair(q){
 let s=setup(),e=exactSetup(),A=q.find(x=>x.label==="nonlocal3").Q.map(r=>r.map(x=>3*x)),local=A.map((r,i)=>r.map((_,j)=>i===j?509742:0)),Q=proposal(s,A),Ql=proposal(s,local),diag=Q.map((r,i)=>r.map((x,j)=>i===j?x:0)),diagl=Ql.map((r,i)=>r.map((x,j)=>i===j?x:0));
 return {full:pair(e,A,Q),diag:pair(e,A,diag),local:pair(e,local,Ql),localdiag:pair(e,local,diagl)};
}
