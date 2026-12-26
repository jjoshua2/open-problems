function eye(n){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)))}function zero(n){return eye(n).map(r=>r.map(()=>0))}function add(A,B,c=1){return A.map((r,i)=>r.map((x,j)=>x+c*B[i][j]))}function scale(A,c){return A.map(r=>r.map(x=>c*x))}function ss(i,j){let A=zero(16);for(let b=0;b<16;b++){let f=((b>>i)^(b>>j))&1;A[b][b]=.25-.5*f;if(f)A[b^((1<<i)|(1<<j))][b]=.5}return A}function eig(A){A=A.map(r=>r.slice());let n=A.length;for(let l=0;l<4000;l++){let v=0,p=0,q=1;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(Math.abs(A[i][j])>v){v=Math.abs(A[i][j]);p=i;q=j}if(v<1e-12)break;let theta=.5*Math.atan2(2*A[p][q],A[q][q]-A[p][p]),c=Math.cos(theta),s=Math.sin(theta),a=A[p][p],b=A[q][q],x=A[p][q];for(let i=0;i<n;i++)if(i!==p&&i!==q){const u=A[i][p],v=A[i][q];A[i][p]=A[p][i]=c*u-s*v;A[i][q]=A[q][i]=s*u+c*v}A[p][p]=c*c*a+s*s*b-2*c*s*x;A[q][q]=s*s*a+c*c*b+2*c*s*x;A[p][q]=A[q][p]=0}return A.map((r,i)=>r[i]).sort((a,b)=>a-b)}

for(const n of [3,5,7,9]) {
 let S=Array.from({length:(1<<n)},(_,i)=>i).filter(i=>i.toString(2).split('1').length-1===Math.floor(n/2)),at=new Map(S.map((s,i)=>[s,i])),M=zero(S.length),nb=n-1;
 for(let i=0;i<nb;i++){let sg=i%2===0?1:-1;for(let k=0;k<S.length;k++){const s=S[k],f=((s>>i)^(s>>(i+1)))&1;M[k][k]+=sg*f/2;if(f)M[at.get(s^((1<<i)|(1<<(i+1))))][k]-=sg/2}}
 // power on shifted PSD, simple numeric spectral estimate.
 let v=S.map((_,i)=>Math.sin((i+1)*1.2345)),l=0;for(let q=0;q<2000;q++){let y=M.map((r,i)=>r.reduce((a,x,j)=>a+x*v[j],0)+(nb+1)*v[i]);l=Math.hypot(...y);v=y.map(x=>x/l)}
 let e=l-(nb+1);text({n,dim:S.length,e,cap:(e/nb)**2})
}
