function eye(n){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)))}function zero(n){return eye(n).map(r=>r.map(()=>0))}function add(A,B,c=1){return A.map((r,i)=>r.map((x,j)=>x+c*B[i][j]))}function scale(A,c){return A.map(r=>r.map(x=>c*x))}function ss(i,j){let A=zero(256);for(let b=0;b<256;b++){let f=((b>>i)^(b>>j))&1;A[b][b]=.25-.5*f;if(f)A[b^((1<<i)|(1<<j))][b]=.5}return A}function eig(A){A=A.map(r=>r.slice());let n=A.length;for(let l=0;l<4000;l++){let v=0,p=0,q=1;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(Math.abs(A[i][j])>v){v=Math.abs(A[i][j]);p=i;q=j}if(v<1e-12)break;let theta=.5*Math.atan2(2*A[p][q],A[q][q]-A[p][p]),c=Math.cos(theta),s=Math.sin(theta),a=A[p][p],b=A[q][q],x=A[p][q];for(let i=0;i<n;i++)if(i!==p&&i!==q){const u=A[i][p],v=A[i][q];A[i][p]=A[p][i]=c*u-s*v;A[i][q]=A[q][i]=s*u+c*v}A[p][p]=c*c*a+s*s*b-2*c*s*x;A[q][q]=s*s*a+c*c*b+2*c*s*x;A[p][q]=A[q][p]=0}return A.map((r,i)=>r[i]).sort((a,b)=>a-b)}

const I=eye(256),P=(i,j)=>add(scale(I,.25),ss(i,j),-1),basis=Array.from({length:256},(_,i)=>i).filter(i=>i.toString(2).split('1').length===5);
function restrict(A){return basis.map(i=>basis.map(j=>A[i][j]))}
function family(g,k,l){const ns0=[],ns1=[],ns2=[];for(let i=0;i<3;i++){ns0[i]=i===k?1:i===l?2:3}let a=4,b=6;for(let i=0;i<3;i++){ns1[i]=i===k?0:a++;ns2[i]=i===l?0:b++}
let H=zero(256),M=zero(256);for(const [c,ns] of [[0,ns0],[1,ns1],[2,ns2]]){for(let i=0;i<3;i++)H=add(H,ss(c,ns[i]),.5);for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)H=add(H,ss(ns[i],ns[j]),g);M=add(M,P(c,ns[0]));M=add(M,P(c,ns[1]),-1)}
return [restrict(H),restrict(M)]}
for(const [g,U]of [[.25,-.426719952],[.3,-.417390351]]){
 let fs=[[0,1],[0,2],[1,2]].map(([k,l])=>family(g,k,l)),best=[1e9];
 for(const t of [.25,.5,.75,1,1.25,1.5,1.75,2,2.5,3,4,5]){let ls=fs.map(([H,M])=>eig(add(H,M,-t))[0]),L=ls.reduce((x,y)=>x+y)/3,b=(3*U-L)/(6*t);if(b<best[0])best=[b,t,ls,b*b]}
 let ge=fs.map(([H,M])=>eig(M).at(-1));text({g,best,ge,geo:(ge.reduce((x,y)=>x+y)/18)**2})
}
