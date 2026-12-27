function verify(pr,cases,lc,fr){
const T=10n**12n,F=10n**50n,S=10n**6n,gd=10n**12n,fd=(a,b)=>a/b-(a<0n&&a%b?1n:0n),cd=(a,b)=>-fd(-a,b),abs=a=>a<0n?-a:a,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a},dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0n),mat=(n,m,f)=>Array.from({length:n},(_,i)=>Array.from({length:m},(_,j)=>f(i,j))),n=32,m=16;
const B=pr.B.map(r=>r.map(BigInt)),V=[],norm=[],det=BigInt(pr.det);
for(let j=0;j<m;j++){let u=B.map(r=>r[j]);for(let k=0;k<j;k++){let z=dot(u,V[k]);u=u.map((x,i)=>norm[k]*x-z*V[k][i]);let d=u.reduce(gcd,0n);u=u.map(x=>x/d)}let d=u.reduce(gcd,0n);u=u.map(x=>x/d);let a=dot(u,u);if(a<=0n||V.some(v=>dot(v,u)!==0n))throw Error("GS");V.push(u);norm.push(a)}
let L=norm.reduce((a,b)=>a/gcd(a,b)*b,1n);let P=mat(n,n,(i,j)=>{let z=V.reduce((z,v,k)=>z+v[i]*v[j]*(L/norm[k]),0n)*det;if(z%L)throw Error("den");return z/L});
for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(dot(P[i],P[j])!==det*P[i][j])throw Error("P2");
for(let i=0;i<n;i++)for(let j=0;j<m;j++)if(dot(P[i],B.map(r=>r[j]))!==det*B[i][j])throw Error("PB");
let dd=det*det,mu=P.map((r,i)=>2n*r[i]-det),C=mat(n,n,(i,j)=>mu[i]*mu[j]+2n*((i===j?P[i][i]*det:0n)-P[i][j]**2n)),D=P.reduce((z,r,i)=>z+r[i]**2n,0n),tr=C.reduce((z,r,i)=>z+r[i],0n),K=4n*P.slice(0,-1).reduce((z,r,i)=>z+r[i+1],0n);if(C.some(r=>r.reduce((a,b)=>a+b)!==0n)||P.reduce((a,r,i)=>a+r[i],0n)!==16n*det||tr<=0n||K<=0n)throw Error("C");
function ex(a,b){ // reciprocal positive Taylor, exact sum with geometric tail. x<=2
 if(a<0n||a>2n*b)throw Error("exp range");
 let k=60n,fac=1n;for(let i=1n;i<=k;i++)fac*=i;let den=fac*b**k,sum=0n,ap=1n,f=1n;for(let i=0n;i<=k;i++){sum+=ap*(fac/f)*b**(k-i);ap*=a;f*=i+1n}
 let rn=ap*(k+2n)*b,rd=f*b**(k+1n)*((k+2n)*b-a);return [fd(F*den*rd,sum*rd+rn*den),cd(F*den,sum)]
}
function interval(a,b){return [fd(T*a,b),cd(T*a,b)]}
let results=[];
for(let c of cases){let A=c.row.A.map(r=>r.map(BigInt)),g=BigInt(c.g),U=BigInt(c.U),kl=0n,kh=0n,ph=0n,lin=0n,exChecked=0;for(let j=0;j<n-1;j++){let d=A.reduce((z,r)=>z+(r[j]-r[j+1])**2n,0n),[l,h]=ex(d,2n*S*S),x=-4n*P[j][j+1],old=c.row.res.expRows[j];if(d!==BigInt(old.z)||P[j][j+1]!==BigInt(old.P)||l< BigInt(old.exp[0])*10n**10n||h>BigInt(old.exp[1])*10n**10n)throw Error("exp containment");exChecked++;kl+=x*(x>=0n?l:h);kh+=x*(x>=0n?h:l)}
for(let i=0;i<n;i++)for(let j=0;j<n;j++){lin+=A[i][j]*C[j][i];for(let k=0;k<n;k++)ph+=A[i][j]*C[j][k]*A[i][k]}
if(ph!==BigInt(c.row.res.ph)||lin!==BigInt(c.row.res.lin))throw Error("moment");
let q=[interval(kl,det*F)[0],interval(kh,det*F)[1]],p=[interval(ph,2n*S*S*dd),interval(-2n*g*lin,gd*S*dd),interval(U*D,1000n*dd),interval(-64n*g*g,gd*gd)],total=q.slice();for(let a of p){total[0]+=a[0];total[1]+=a[1]}if(total[0]<BigInt(c.interval[0])||total[1]>BigInt(c.interval[1]))throw Error("interval");
results.push({name:c.name,g:c.g,total:total.map(String),exChecked});
}
return {orthogonalNorms:norm.map(String),D:String(D),results}}
module.exports=verify;