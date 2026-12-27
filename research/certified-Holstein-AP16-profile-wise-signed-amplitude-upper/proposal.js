
function blockRitz(f,basis,outer,qopt,iterations=25){
 const n=basis.length,N=f.masks.length,K=N*n,assert=(x,m)=>{if(!x)throw Error(m)};
 const b=basis.map(x=>({a:x.a/100,b:x.b/100,k:x.k})),nr=(a,b,z)=>16*a*a+2*a*b*z[0]+b*b*z[1];
 const mul=(A,B,transpose=false)=>{let C=new Float64Array(n*n);for(let i=0;i<n;i++)for(let j=0;j<n;j++){let s=0;for(let k=0;k<n;k++)s+=A[i*n+k]*B[transpose?j*n+k:k*n+j];C[i*n+j]=s}return C};
 let types=[],byType=new Map,loc=new Int32Array(N),minPivot=Infinity;
 for(let x=0;x<N;x++){let z=f.z[x],key=z.join(",");if(!byType.has(key)){
  let G=new Float64Array(n*n),H=G.slice(),L=G.slice(),I=G.slice();
  for(let i=0;i<n;i++)for(let j=0;j<n;j++){let u=b[i],v=b[j],over=Math.exp(-nr(u.a-v.a,u.b-v.b,z)/8);G[i*n+j]=over;H[i*n+j]=over*(-9+(16*u.a*v.a+(u.a*v.b+u.b*v.a)*z[0]+u.b*v.b*z[1])/4-1.5*(16*(u.a+v.a)+(u.b+v.b)*z[0])/4)}
  for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let s=G[i*n+j]+(i===j?1e-7:0);for(let k=0;k<j;k++)s-=L[i*n+k]*L[j*n+k];if(i===j){assert(s>1e-10,"Gram numerical pivot");minPivot=Math.min(minPivot,s);L[i*n+i]=Math.sqrt(s)}else L[i*n+j]=s/L[j*n+j]}
  for(let j=0;j<n;j++)for(let i=0;i<n;i++){let s=i===j?1:0;for(let k=0;k<i;k++)s-=L[i*n+k]*I[k*n+j];I[i*n+j]=s/L[i*n+i]}
  byType.set(key,types.length);types.push({z,L,I,A:mul(mul(I,H),I,true)})
 }loc[x]=byType.get(key)}
 let E=f.edges.length,from=new Int32Array(E),to=from.slice(),etype=from.slice(),emats=[],emap=new Map;
 for(let k=0;k<E;k++){let {i,j,c}=f.edges[k];from[k]=i;to[k]=j;let key=[loc[i],loc[j],...c].join(",");if(!emap.has(key)){
  let H=new Float64Array(n*n);for(let a=0;a<n;a++)for(let d=0;d<n;d++){let u=b[a],v=b[d],cr=u.a*v.a*c[0]+u.a*v.b*c[1]+u.b*v.a*c[2]+u.b*v.b*c[3],r=nr(u.a,u.b,f.z[i])+nr(v.a,v.b,f.z[j])-2*cr;assert(r>=-1e-10,"negative distance");H[a*n+d]=-Math.exp(-r/8)}
  emap.set(key,emats.length);emats.push(mul(mul(types[loc[i]].I,H),types[loc[j]].I,true));
 }etype[k]=emap.get(key)}
 const dot=(a,b)=>{let s=0;for(let i=0;i<K;i++)s+=a[i]*b[i];return s},norm=a=>Math.sqrt(dot(a,a));
 function apply(x){let y=new Float64Array(K);for(let i=0;i<N;i++){let A=types[loc[i]].A,ix=i*n;for(let a=0;a<n;a++){let z=0;for(let b=0;b<n;b++)z+=A[a*n+b]*x[ix+b];y[ix+a]=z}}
  for(let k=0;k<E;k++){let A=emats[etype[k]],i=from[k]*n,j=to[k]*n;for(let a=0;a<n;a++){let q=x[i+a],z=0;for(let b=0;b<n;b++){let w=A[a*n+b];z+=w*x[j+b];y[j+b]+=w*q}y[i+a]+=z}}return y
 }
 let v=new Float64Array(K);for(let i=0;i<N;i++){let L=types[loc[i]].L,u=b.map((a,j)=>outer[j]/1e8*(a.k===2?qopt[i]/1e14:f.qs[a.k][i]));for(let a=0;a<n;a++){let y=0;for(let j=a;j<n;j++)y+=L[j*n+a]*u[j];v[i*n+a]=y}}
 let vNorm=norm(v);for(let i=0;i<K;i++)v[i]/=vNorm;
 let V=[],alph=[],bet=[],baseline=dot(v,apply(v)),steps=0;
 for(let t=0;t<iterations;t++){V.push(v);let w=apply(v),a=dot(v,w);alph.push(a);
  // twice full modified Gram-Schmidt, to avoid false breakdown.
  for(let pass=0;pass<2;pass++)for(let u of V){let r=dot(u,w);for(let j=0;j<K;j++)w[j]-=r*u[j]}
  let beta=norm(w);bet.push(beta);steps++;if(beta<1e-9)break;v=w;for(let j=0;j<K;j++)v[j]/=beta;
 }
 // Projected tridiagonal eigenvector via Jacobi rotation (small).
 let m=V.length,A=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>i===j?alph[i]:j===i+1?bet[i]:i===j+1?bet[j]:0)),W=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>+(i===j)));
 for(let sweep=0;sweep<100*m*m;sweep++){let p=0,q=0,z=0;for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(Math.abs(A[i][j])>z){p=i;q=j;z=Math.abs(A[i][j])}if(z<1e-12)break;
 let a=A[p][p],b=A[q][q],x=A[p][q],theta=Math.atan2(2*x,b-a)/2,c=Math.cos(theta),s=Math.sin(theta);for(let k=0;k<m;k++)if(k!==p&&k!==q){let u=A[k][p],v=A[k][q];A[k][p]=A[p][k]=c*u-s*v;A[k][q]=A[q][k]=s*u+c*v}
 A[p][p]=c*c*a-2*c*s*x+s*s*b;A[q][q]=s*s*a+2*c*s*x+c*c*b;A[p][q]=A[q][p]=0;
 for(let k=0;k<m;k++){let u=W[k][p],v=W[k][q];W[k][p]=c*u-s*v;W[k][q]=s*u+c*v}}
 let j=0;for(let i=1;i<m;i++)if(A[i][i]<A[j][j])j=i;let z=new Float64Array(K);for(let i=0;i<m;i++)for(let k=0;k<K;k++)z[k]+=W[i][j]*V[i][k];
 let energy=dot(z,apply(z))/dot(z,z);assert(Math.abs(energy-A[j][j])<1e-6,"Ritz mismatch");
 let raw=Array.from({length:n},()=>new Float64Array(N)),maxRaw=0;for(let i=0;i<N;i++){let L=types[loc[i]].L;for(let a=n-1;a>=0;a--){let x=z[i*n+a];for(let b=a+1;b<n;b++)x-=L[b*n+a]*raw[b][i];raw[a][i]=x/L[a*n+a];maxRaw=Math.max(maxRaw,Math.abs(raw[a][i]))}}
 let integers=raw.map(x=>Array.from(x,v=>Math.round(v/maxRaw*1e12)));
 return {baseline,energy,ritz:A[j][j],steps,types:types.length,edgeTypes:emats.length,minPivot,raw:integers,alph,bet};
}
