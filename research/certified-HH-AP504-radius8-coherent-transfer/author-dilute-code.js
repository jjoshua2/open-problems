
function exactProjector(B,nu_num=1n,nu_den=1n){
 let n=B.length,m=B[0].length,Q=B.map(r=>r.map(BigInt)),G=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>Q.reduce((a,r)=>a+r[i]*r[j],0n))),A=G.map((r,i)=>r.concat(Array.from({length:m},(_,j)=>i===j?1n:0n))),prev=1n,pivots=[];
 for(let k=0;k<m;k++){let p=A[k][k];if(p<=0n)throw Error("pivot");for(let i=0;i<m;i++)if(i!==k){let z=A[i][k];for(let j=0;j<2*m;j++)if(j!==k){let x=p*A[i][j]-z*A[k][j];if(x%prev)throw Error("Bareiss division");A[i][j]=x/prev}A[i][k]=0n}prev=p;pivots.push(String(p))}
 let det=prev,adj=A.map(r=>r.slice(m));for(let i=0;i<m;i++)for(let j=0;j<m;j++){let z=G[i].reduce((s,x,k)=>s+x*adj[k][j],0n);if(z!==(i===j?det:0n)||A[i][j]!==(i===j?det:0n))throw Error("inverse")}
 let T=Q.map(r=>Array.from({length:m},(_,j)=>r.reduce((s,x,k)=>s+x*adj[k][j],0n))),P=T.map(r=>Q.map(t=>r.reduce((s,x,k)=>s+x*t[k],0n))),den2=det*det;
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){if(P[i][j]!==P[j][i])throw Error("sym");let z=P[i].reduce((s,x,k)=>s+x*P[k][j],0n);if(z!==det*P[i][j])throw Error("projector")}
 if(P.reduce((s,r,i)=>s+r[i],0n)!==BigInt(m)*det)throw Error("trace");
 let mu=P.map((r,i)=>2n*r[i]*nu_den-nu_num*det),C=P.map((r,i)=>r.map((v,j)=>mu[i]*mu[j]+nu_den*nu_den*(i===j?2n*v*(det-v):-2n*v*v))),D=P.reduce((s,r,i)=>s+r[i]**2n,0n);
 for(let r of C)if(r.reduce((s,v)=>s+v,0n)!==0n)throw Error("fixed N covariance");
 return{n,m,G,det,adj,P,C,D,pivots,nu_num,nu_den}
}
function exactCoherent(s,A,U_num,U_den,g_num,g_den,w_num=1n,w_den=2n,AS=1000000n){
 let {n,det,P,C,D,nu_num,nu_den}=s,dd=det*det,ccden=dd*nu_den*nu_den,F=10n**40n,T=10n**12n;
 const fd=(a,b)=>a/b-(a<0n&&a%b?1n:0n),cd=(a,b)=>-fd(-a,b),ival=(a,b)=>[fd(a*T,b),cd(a*T,b)];
 let X=A.map(r=>r.map(BigInt));if(X.length!==n||X.some(r=>r.length!==n))throw Error("A");
 // Taylor direct alternating Lagrange bracket for exp(-x), x>=0, at common exact rational denominator2 AS².
 let denE=2n*AS*AS,fac=[1n],pow=[1n];for(let k=1;k<=31;k++){fac.push(fac[k-1]*BigInt(k));pow.push(pow[k-1]*denE)}
 function exp(x){function p(N){let z=0n,w=1n;for(let k=0;k<=N;k++){z+=(k%2?-1n:1n)*w*(fac[N]/fac[k])*pow[N-k];w*=x}return[z,fac[N]*pow[N]]}let [a,b]=p(31),[c,d]=p(30);if(a<=0n||c<0n)throw Error("exp bracket");return[fd(a*F,b),cd(c*F,d)]}
 let kl=0n,ku=0n,expRows=[];for(let j=0;j<n-1;j++){let z=0n;for(let i=0;i<n;i++)z+=(X[i][j]-X[i][j+1])**2n;let [a,b]=exp(z),coef=-4n*P[j][j+1];kl+=coef*(coef>=0n?a:b);ku+=coef*(coef>=0n?b:a);expRows.push({j,z:String(z),exp:[String(a),String(b)],P:String(P[j][j+1])})}
 let AC=X.map(r=>C[0].map((_,j)=>r.reduce((s,v,k)=>s+v*C[k][j],0n))),ph=0n,lin=0n;for(let i=0;i<n;i++){lin+=AC[i][i];for(let j=0;j<n;j++)ph+=AC[i][j]*X[i][j]}if(ph<0n)throw Error("covariance");
 let components={kin:[fd(kl*T,det*F),cd(ku*T,det*F)],ph:ival(w_num*ph,w_den*AS*AS*ccden),lin:ival(-2n*g_num*lin,g_den*AS*ccden),U:ival(U_num*D,U_den*dd),uniform:ival(-g_num*g_num*BigInt(n)*w_den*nu_num*nu_num,g_den*g_den*w_num*nu_den*nu_den)};
 let total=[0n,0n];for(let a of Object.values(components)){total[0]+=a[0];total[1]+=a[1]}return{interval:total.map(String),components:Object.fromEntries(Object.entries(components).map(([k,v])=>[k,v.map(String)])),ph:String(ph),lin:String(lin),expRows,AS:String(AS)}
}
