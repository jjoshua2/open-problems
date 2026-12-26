function proposal(d,w=.5){let alpha=w/2,I=[1/(2*alpha),Math.sqrt(Math.PI)/(4*alpha**1.5)];for(let k=0;k<2*d+5;k++)I[k+2]=(k+2)/(2*alpha)*I[k];
let basis=Array.from({length:d},(_,i)=>Array.from({length:d+1},(_,j)=>i===0?(j<2?1:0):(j===i+1?1:0)));
function op(p){return p.map((v,k)=>w*(k+1)*v+(p[k+1]||0)-(k+2)**2*(p[k+2]||0))}
function ip(a,b){let s=0;for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)s+=a[i]*b[j]*I[i+j];return s}
let G=basis.map(a=>basis.map(b=>ip(a,b))),H=basis.map(a=>basis.map(b=>ip(a,op(b)))),L=Array.from({length:d},()=>Array(d).fill(0));
for(let i=0;i<d;i++)for(let j=0;j<=i;j++){let s=G[i][j];for(let k=0;k<j;k++)s-=L[i][k]*L[j][k];if(i===j){if(s<=0)throw Error("Cholesky "+i);L[i][j]=Math.sqrt(s)}else L[i][j]=s/L[j][j]}
let Li=Array.from({length:d},()=>Array(d).fill(0));for(let j=0;j<d;j++)for(let i=0;i<d;i++){let s=i===j?1:0;for(let k=0;k<i;k++)s-=L[i][k]*Li[k][j];Li[i][j]=s/L[i][i]}
let B=Li.map(a=>Li.map(b=>a.reduce((s,v,i)=>s+v*b.reduce((u,w,j)=>u+H[i][j]*w,0),0))),V=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>i===j?1:0));
for(let t=0;t<100*d*d;t++){let a=0,b=1,ma=0;for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)if(Math.abs(B[i][j])>ma){ma=Math.abs(B[i][j]);a=i;b=j}if(ma<1e-13)break;let theta=.5*Math.atan2(2*B[a][b],B[b][b]-B[a][a]),c=Math.cos(theta),s=Math.sin(theta);let A=B[a][a],D=B[b][b],C=B[a][b];for(let i=0;i<d;i++)if(i!==a&&i!==b){let x=B[i][a],y=B[i][b];B[i][a]=B[a][i]=c*x-s*y;B[i][b]=B[b][i]=s*x+c*y}B[a][a]=c*c*A-2*c*s*C+s*s*D;B[b][b]=s*s*A+2*c*s*C+c*c*D;B[a][b]=B[b][a]=0;for(let i=0;i<d;i++){let x=V[i][a],y=V[i][b];V[i][a]=c*x-s*y;V[i][b]=s*x+c*y}}
let ix=Array.from({length:d},(_,i)=>i).reduce((a,b)=>B[a][a]<=B[b][b]?a:b),c=Array.from({length:d},(_,i)=>Li.reduce((s,r,j)=>s+r[i]*V[j][ix],0)),p=Array.from({length:d+1},(_,i)=>basis.reduce((s,r,j)=>s+r[i]*c[j],0));p=p.map(x=>x/p[0]);let v=op(p),N=ip(p,p),E=ip(p,v)/N,Var=ip(v,v)/N-E*E;return {d,w,p,E,Var,lower:E-Var/(3*w-E)+w,total:E+w}}
