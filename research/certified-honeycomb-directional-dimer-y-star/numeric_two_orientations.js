function eye(n){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)))}function zero(n){return eye(n).map(r=>r.map(()=>0))}function add(A,B,c=1){return A.map((r,i)=>r.map((x,j)=>x+c*B[i][j]))}function scale(A,c){return A.map(r=>r.map(x=>c*x))}function ss(i,j){let A=zero(16);for(let b=0;b<16;b++){let f=((b>>i)^(b>>j))&1;A[b][b]=.25-.5*f;if(f)A[b^((1<<i)|(1<<j))][b]=.5}return A}function eig(A){A=A.map(r=>r.slice());let n=A.length;for(let l=0;l<4000;l++){let v=0,p=0,q=1;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(Math.abs(A[i][j])>v){v=Math.abs(A[i][j]);p=i;q=j}if(v<1e-12)break;let theta=.5*Math.atan2(2*A[p][q],A[q][q]-A[p][p]),c=Math.cos(theta),s=Math.sin(theta),a=A[p][p],b=A[q][q],x=A[p][q];for(let i=0;i<n;i++)if(i!==p&&i!==q){const u=A[i][p],v=A[i][q];A[i][p]=A[p][i]=c*u-s*v;A[i][q]=A[q][i]=s*u+c*v}A[p][p]=c*c*a+s*s*b-2*c*s*x;A[q][q]=s*s*a+c*c*b+2*c*s*x;A[p][q]=A[q][p]=0}return A.map((r,i)=>r[i]).sort((a,b)=>a-b)}
const I=eye(16),P=(i,j)=>add(scale(I,.25),ss(i,j),-1),M=add(scale(add(P(0,1),P(2,3)),.5),P(1,2),-1);
const geom=eig(M);text({geomMin:geom[0],geomMax:geom[15],geoCap:geom[15]**2/4});
for(const [g,U] of [[.25,-.426719952],[.3,-.417390351]]){
const H=add(add(scale(add(ss(0,1),ss(2,3)),.25),ss(1,2),.5),add(ss(0,2),ss(1,3)),g);
const G=[];for(let i=0;i<121;i++){const t=i*.05;G.push([t,eig(add(H,M,-t))[0]])}
let best=[1e9];for(const [t,L] of G)for(const [u,K] of G)if(t+u>0){const b=(2*U-L-2*K)/(2*(t+u));if(b<best[0])best=[b,t,u,L,K,b*b]}
text({g,best})
}
