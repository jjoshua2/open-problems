function propose(input){
const basis=[];for(let sg of [1,-1])for(let k=0;k<=1;k++)for(let i=0;i<=3;i++)for(let j=0;j<=3;j++)if(i+j+2*k<=(sg===1?3:2))basis.push([i,2*k+(sg===-1?1:0),j,sg]);
const gauss=n=>{let a=[];for(let i=0;i<n;i++){let z=Math.cos(Math.PI*(i+.75)/(n+.5)),d;for(let k=0;k<20;k++){let p=1,q=0;for(let j=1;j<=n;j++){let t=q;q=p;p=((2*j-1)*z*q-(j-1)*t)/j}d=n*(z*p-q)/(z*z-1);let y=z-p/d;if(Math.abs(y-z)<1e-15)break;z=y}a.push([(z+1)/2,1/((1-z*z)*d*d)])}return a};
const b=JSON.parse(input).trials[0].coefficients.map(([i,j,k,c])=>[i,2*j,k,c.split('/').map(Number).reduce((a,b)=>a/b)]);let N=basis.length,M=Array.from({length:N},()=>new Float64Array(N)),rhs=new Float64Array(N),gg=0;
let g=gauss(15),gs=gauss(40),L=-2.903724674300196;
for(let [sx,sw] of gs)for(let [y,yw] of g)for(let [z,zw] of g){
let s=sx*24,u=s*y,t=u*z,Q=(s*s-t*t)*u,rp=s+t,rm=s-t,r1=rp*rp/4,r2=rm*rm/4,r12=(s*s+t*t-2*u*u)/4;
let w=sw*24*yw*zw*s*u/(12*Q),e=Math.exp(-1.5*s),et=Math.exp(-2.5*s),target=0;for(let [i,j,k,c] of b)target+=c*s**i*t**j*u**k;target*=Q*et;
let X=basis.map(([i,j,k,sg])=>{let F=s**i*t**j*u**k*e,fs=F*(i/s-1.5),ft=j*F/t,fu=k*F/u,fss=F*((i/s-1.5)**2-i/s**2),ftt=j*(j-1)*F/t**2,fuu=k*(k-1)*F/u**2,su=fs*k/u,tu=ft*k/u;
let base=-Q*(fss+ftt+fuu+L*F)-4*s*u*fs+4*t*u*ft-2*(s*s-t*t)*fu-2*s*(u*u-t*t)*su-2*t*(s*s-u*u)*tu-8*s*u*F+(s*s-t*t)*F;
let g1=2*rm*u*(fs+ft)+(sg<0?2*(s*s-t*t)*fu:0),g2=2*rp*u*sg*(fs-ft)-(sg<0?2*(s*s-t*t)*fu:0);return [base-g1,sg*base-g2]});
let dot=(a,b)=>a[0]*b[0]*r1+a[1]*b[1]*r2+(a[0]*b[1]+a[1]*b[0])*r12;
gg+=w*dot([target,target],[target,target]);for(let i=0;i<N;i++){rhs[i]+=w*dot(X[i],[target,target]);for(let j=0;j<=i;j++)M[i][j]+=w*dot(X[i],X[j])}
}
for(let i=0;i<N;i++)for(let j=0;j<i;j++)M[j][i]=M[i][j];let A=M.map(x=>Array.from(x)),v=Array.from(rhs);
for(let i=0;i<N;i++){let p=A[i][i];for(let j=i+1;j<N;j++){let a=A[j][i]/p;for(let k=i;k<N;k++)A[j][k]-=a*A[i][k];v[j]-=a*v[i]}}
let q=Array(N).fill(0);for(let i=N-1;i>=0;i--){q[i]=(v[i]-q.slice(i+1).reduce((z,x,j)=>z+x*A[i][j+i+1],0))/A[i][i]}
let err=gg-2*q.reduce((a,x,i)=>a+x*rhs[i],0)+q.reduce((a,x,i)=>a+x*q.reduce((b,y,j)=>b+y*M[i][j],0),0);return {basis,q,res:Math.sqrt(err/.002209)}
}