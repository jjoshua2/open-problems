
function amplitudeClass(s,A0,lam,AS=1000000n,LS=1000000n){
 const F=10n**40n,T=10n**12n,fd=(a,b)=>a/b-(a<0n&&a%b?1n:0n),cd=(a,b)=>-fd(-a,b),iv=(a,b)=>[fd(a*T,b),cd(a*T,b)],n=s.n,det=s.det,Cden=det*det*s.nu_den*s.nu_den;
 let X=A0.map(r=>r.map(BigInt)),AC=X.map(r=>s.C[0].map((_,j)=>r.reduce((v,x,k)=>v+x*s.C[k][j],0n))),ph=0n,lin=0n;for(let i=0;i<n;i++){lin+=AC[i][i];for(let j=0;j<n;j++)ph+=AC[i][j]*X[i][j]}
 let z=[];for(let j=0;j<n-1;j++)z.push(X.reduce((s,r)=>s+(r[j]-r[j+1])**2n,0n));let K=s.P.slice(0,-1).map((r,i)=>4n*r[i+1]);if(K.some(x=>x<=0n))throw Error("K positive");let W=z.reduce((s,x,j)=>s+x*K[j],0n);
 // (1-x)e^(-x/2) >= -1/2 globally; min at x=3 and e^1.5>4.
 let mnum=4n*ph*det-W*Cden,mden=2n*AS*AS*Cden*det,mTicks=fd(mnum*T,mden);if(mTicks<=0n)throw Error("curvature");
 let argDen=2n*AS*AS*LS*LS,fac=[1n],pw=[1n];for(let k=1;k<=31;k++){fac.push(fac[k-1]*BigInt(k));pw.push(pw[k-1]*argDen)}function exp(x){function p(N){let v=0n,w=1n;for(let k=0;k<=N;k++){v+=(k&1?-1n:1n)*w*(fac[N]/fac[k])*pw[N-k];w*=x}return[v,fac[N]*pw[N]]}let[a,b]=p(31),[c,d]=p(30);if(a<=0n)throw Error("exp");return[fd(a*F,b),cd(c*F,d)]}
 let dl=0n,du=0n;for(let j=0;j<n-1;j++){let [a,b]=exp(lam*lam*z[j]),v=K[j]*z[j]*lam;dl+=v*a;du+=v*b}
 let den=det*AS*AS*LS*F,der=[fd(dl*T,den),cd(du*T,den)],phD=iv(2n*ph*lam,Cden*AS*AS*LS),linD=iv(-2n*lin,Cden*AS);for(let j=0;j<2;j++)der[j]+=phD[j]+linD[j];let dmax=der.map(v=>v<0n?-v:v).reduce((a,b)=>a>b?a:b),loss=cd(dmax*dmax,2n*mTicks);
 let q=X.map(r=>r.map(v=>v*lam)),eval0=exactCoherent(s,q,0n,1n,1n,1n,1n,1n,AS*LS),lower=BigInt(eval0.interval[0])-loss;return{lam:String(lam),scale:String(LS),interval:eval0.interval,lower:String(lower),curvatureTicks:String(mTicks),derivativeTicks:der.map(String),lossTicks:String(loss),ph:String(ph),lin:String(lin),weightedZ:String(W),eval0}
}
