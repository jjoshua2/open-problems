function peer(qA,qB){
 const T=10n**12n,B=6n*T*T,G=[T,1414213562370n],f=[1n];for(let i=1;i<=18;i++)f.push(f[i-1]*BigInt(i));
 const A=[];for(let a=0;a<=18;a++)for(let b=0;b<=18-a;b++)for(let c=0;c<=18-a-b;c++)for(let d=0;d<=18-a-b-c;d++)for(let e=0;e<=18-a-b-c-d;e++)A.push([a,b,c,d,e]);
 const map=new Map(A.map((a,i)=>[a.join(','),i])),q=[qA,qB].map(a=>a.map(BigInt)),N=[0n,0n],K=[0n,0n],P=[0n,0n],C=[0n,0n];let X=0n,links=0;
 for(let i=A.length-1;i>=0;i--){let a=A[i],r=a.reduce((s,x)=>s+x,0),m=a.reduce((s,x,k)=>s+(k+1)*x,0)%6,k=BigInt([-2,-1,1,2,1,-1][m]),w=f[18]/a.reduce((s,x)=>s*f[x],1n)*B**BigInt(18-r);
 X+=w*(G[0]*G[1])**BigInt(r)*q[0][i]*q[1][i];
 for(let j=0;j<2;j++){let v=q[j][i],W=w*G[j]**BigInt(2*r),n=W*v*v;N[j]+=n;K[j]+=k*n;P[j]+=BigInt(r)*n;}
 if(r<18)for(let p=0;p<5;p++){let z=a.slice();z[p]++;let j=map.get(z.join(','));if(j===undefined)throw Error('up');links++;for(let s=0;s<2;s++)C[s]+=2n*(w/B)*G[s]**BigInt(2*r+2)*q[s][i]*q[s][j];}
 }
 return {N,K,P,C,X,links:[links,links],count:A.length};
}
function certify(raw){
 const S=10n**42n,T=10n**12n,G=[T,1414213562370n],B=6n*T*T,L=[-2471477664240n,-3000756231017n],U=[-2471477664238n,-3000756231014n],beta=[-1400000000000n,-2600000000000n];
 const f=(a,b)=>{let t=a/b;return a<0n&&a%b!==0n?t-1n:t},c=(a,b)=>-f(-a,b),R=(a,b)=>[f(S*a,b),c(S*a,b)],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[1],a[1]-b[0]],mul=(a,b)=>{let x=a.flatMap(i=>b.map(j=>i*j)).sort((i,j)=>i<j?-1:i>j?1:0);return[f(x[0],S),c(x[3],S)]},sq=a=>{if(a[0]<0n)throw Error('positive expected');return mul(a,a)},rt=n=>{let lo=0n,hi=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(hi-lo>1n){let m=(hi+lo)>>1n;if(m*m<=n)lo=m;else hi=m}return lo},sqrt=a=>[rt(a[0]*S),rt(a[1]*S)+1n];
 let N=raw.N.map(BigInt),K=raw.K.map(BigInt),P=raw.P.map(BigInt),C=raw.C.map(BigInt),X=BigInt(raw.X),F=R(X*X,N[0]*N[1]),d=L.map((x,i)=>sqrt(R(U[i]-x,beta[i]-x))),eps=d[0][1]+d[1][1],ee=[eps,eps],one=[S,S],Ds=sq(ee),Fs=sqrt(F),Gs=sqrt(sub(one,F)),cs=sqrt(sub(one,Ds));
 if(Ds[1]>=F[0]||Ds[1]>=S-F[1])throw Error('angle guard');
 let rel=[sq(sub(mul(Fs,cs),mul(Gs,ee)))[0],sq(add(mul(Fs,cs),mul(Gs,ee)))[1]];
 // alternating exact series via universal 64! B^64 denominator, avoid reciprocal method
 let n=(G[1]-G[0])**2n,fac=[1n];for(let k=1;k<=64;k++)fac.push(fac[k-1]*BigInt(k));let den=fac[64]*B**64n,lo=0n,hi=0n;for(let k=0;k<=64;k++){let z=fac[64]/fac[k]*B**BigInt(64-k)*n**BigInt(k)*BigInt(k%2?-1:1);hi+=z;if(k<64)lo+=z}let uni=[f(S*lo,den),c(S*hi,den)];
 let own=[],cross=[],poles=[];
 for(let i=0;i<2;i++){let eNum=B*(K[i]+P[i]-C[i])-G[i]**2n*N[i],eDen=B*N[i];if(eNum*T>U[i]*eDen||eNum*T<L[i]*eDen)throw Error('own ray');own.push(R(eNum,eDen));let j=1-i,en=B*(G[j]*(K[j]+P[j])-G[i]*C[j])-G[i]**2n*G[j]*N[j],ed=B*G[j]*N[j];cross.push(R(en,ed));poles.push(f(S*(beta[i]*ed-T*en),(beta[i]-L[i])*ed)-d[j][1]);}
 let ctrl=mul([poles[0]>poles[1]?poles[0]:poles[1],S],uni),full=mul(rel,uni);
 return {S,F,d,eps,rel,uni,own,cross,poles,ctrl,full};
}
