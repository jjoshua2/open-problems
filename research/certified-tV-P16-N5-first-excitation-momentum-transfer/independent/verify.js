function tvIndependent() {
 const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c},bits=m=>Array.from({length:16},(_,i)=>i).filter(i=>m>>i&1), mom=(a,b)=>((a%4+b%4)%4)+4*(((a>>2)+(b>>2))%4),R=[1,0,-1,0],I=[0,1,0,-1],phase=(k,x)=>((k%4)*(x%4)+(k>>2)*(x>>2))%4;
 const edges=[];for(let x=0;x<16;x++){edges.push([x,(x%4+1)%4+4*(x>>2)]);edges.push([x,x%4+4*((x>>2)+1)%16])} // second y wraps above formula corrected below
 edges.length=0;for(let x=0;x<16;x++){edges.push([x,(x%4+1)%4+4*(x>>2)]);edges.push([x,x%4+4*(((x>>2)+1)%4)])}
 const pairs=Array.from({length:16},()=>[]);for(let a=0;a<16;a++)for(let b=a+1;b<16;b++){let z=edges.map(([x,y])=>{let p=(phase(a,x)+phase(b,y))%4,q=(phase(b,x)+phase(a,y))%4;return [R[p]-R[q],I[p]-I[q]]});pairs[mom(a,b)].push({a,b,z})}
 let Wpair=new Map,checks=0;for(let g of pairs)for(let p of g)for(let q of g){let r=0,i=0;for(let j=0;j<edges.length;j++){let [a,b]=p.z[j],[c,d]=q.z[j];r+=a*c+b*d;i+=a*d-b*c}if(i||r%16)throw Error('pair complex');Wpair.set([p.a,p.b,q.a,q.b].join(),r/16);checks++}
 let groups=Array.from({length:16},()=>[]),hist=Array(6).fill(0);for(let m=0;m<65536;m++)if(pop(m)===5){let a=bits(m),k=a.reduce(mom,0);groups[k].push(m);let w=edges.reduce((r,[i,j])=>r+((m>>i&1)&&(m>>j&1)),0);hist[w]++}
 const K0=[-2,0,2,0],K=k=>K0[k%4]+K0[k>>2],blocks=[],counts=[];for(let k=0;k<16;k++){let st=groups[k],n=st.length,idx=new Map(st.map((m,i)=>[m,i])),W=Array.from({length:n},()=>new Int32Array(n)),T=new Int32Array(n);for(let j=0;j<n;j++){let m=st[j],a=bits(m);T[j]=a.reduce((r,p)=>r+K(p),0);for(let h=0;h<a.length;h++)for(let l=h+1;l<a.length;l++){let p=a[h],q=a[l],res=m^(1<<p)^(1<<q),sg=(h+l-1)%2?-1:1;for(let x of pairs[mom(p,q)]){let b=x.a,c=x.b;if((res>>b&1)||(res>>c&1))continue;let sign=sg*((pop(res&((1<<c)-1)))%2?-1:1),z=res|(1<<c);sign*=pop(z&((1<<b)-1))%2?-1:1;z|=1<<b;let i=idx.get(z);if(i===undefined)throw Error('momentum');W[i][j]+=sign*Wpair.get([b,c,p,q].join())}}}let nz=0;for(let i=0;i<n;i++)for(let j=0;j<n;j++){if(W[i][j]!==W[j][i])throw Error('herm');if(W[i][j])nz++}blocks.push({T,W,st});counts.push(nz)}
 let maps=0;const fs=[(x,y)=>[x,y],(x,y)=>[y,4-x],(x,y)=>[4-x,4-y],(x,y)=>[4-y,x],(x,y)=>[4-x,y],(x,y)=>[x,4-y],(x,y)=>[y,x],(x,y)=>[4-y,4-x]];for(let k=0;k<16;k++)for(let f of fs){let tr=i=>{let [x,y]=f(i%4,i>>2);return x%4+4*(y%4)},b=blocks[tr(k)],a=blocks[k],idx=new Map(b.st.map((m,i)=>[m,i])),perm=a.st.map(m=>{let u=bits(m).map(tr),sg=1;for(let i=0;i<u.length;i++)for(let j=0;j<i;j++)if(u[j]>u[i])sg=-sg;return [idx.get(u.reduce((z,p)=>z|1<<p,0)),sg]});for(let i=0;i<a.st.length;i++){let [u,s]=perm[i];if(a.T[i]!==b.T[u])throw Error('Ksym');for(let j=0;j<a.st.length;j++){let [v,t]=perm[j];if(a.W[i][j]!==s*t*b.W[u][v])throw Error('Wsym');maps++}}}
 return {blocks,hist,checks,maps,counts,edges}
}
function exactInertia(block,V10,eTicks) {
 const n=block.st.length,den=16000000n,diag=block.T,W=block.W,vt=BigInt(V10),et=BigInt(eTicks);
 // A=H-E in integer units 16e6; W is 16W, V=V10/10
 let A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>100000n*vt*BigInt(W[i][j])+(i===j?den*BigInt(diag[i])-16n*et:0n)));
 let M=A.map(r=>Float64Array.from(r,x=>Number(x)/Number(den))),L=Array.from({length:n},()=>new Float64Array(n)),p=Array.from({length:n},(_,i)=>i),pmin=Infinity;
 // symmetric diagonal pivoting; update Schur M, retain preceding L rows
 for(let i=0;i<n;i++){let j=i;for(let k=i+1;k<n;k++)if(Math.abs(M[k][k])>Math.abs(M[j][j]))j=k;if(j!==i){[M[i],M[j]]=[M[j],M[i]];for(let k=0;k<n;k++){let t=M[k][i];M[k][i]=M[k][j];M[k][j]=t}[L[i],L[j]]=[L[j],L[i]];[p[i],p[j]]=[p[j],p[i]]}
 let d=M[i][i];pmin=Math.min(pmin,Math.abs(d));if(!Number.isFinite(d)||d===0)throw Error('proposal zero');L[i][i]=1;for(let j=i+1;j<n;j++)L[j][i]=M[j][i]/d;for(let j=i+1;j<n;j++)for(let k=j;k<n;k++){M[k][j]-=L[j][i]*L[k][i]*d;M[j][k]=M[k][j]}}
 // B=L^-1 triangular, exact verifier only uses rounded B with nonzero diagonal.
 let scale=2**40,Q=BigInt(scale),Binv=Array.from({length:n},()=>new Float64Array(n)),B=Array.from({length:n},()=>Array(n).fill(0n));for(let i=0;i<n;i++){Binv[i][i]=1;B[i][i]=Q;for(let j=0;j<i;j++){let z=0;for(let k=j;k<i;k++)z+=L[i][k]*Binv[k][j];Binv[i][j]=-z;let q=Math.round(-z*scale);if(!Number.isSafeInteger(q))throw Error('proposal overflow');B[i][j]=BigInt(q)}}
 let AP=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>A[p[i]][p[j]])),cols=Array.from({length:n},(_,j)=>AP.map((r,i)=>[i,r[j]]).filter(x=>x[1]!==0n));
 let BA=Array.from({length:n},()=>Array(n).fill(0n));for(let i=0;i<n;i++)for(let j=0;j<n;j++){let z=0n;for(let [k,a] of cols[j])if(k<=i)z+=B[i][k]*a;BA[i][j]=z}
 let radii=Array(n).fill(0n),d=Array(n).fill(0n),abs=x=>x<0n?-x:x;for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let z=0n;for(let k=0;k<=j;k++)z+=BA[i][k]*B[j][k];if(i===j)d[i]=z;else{radii[i]+=abs(z);radii[j]+=abs(z)}}
 let margins=d.map((x,i)=>abs(x)-radii[i]),min=margins.reduce((a,b)=>a<b?a:b),neg=d.filter(x=>x<0n).length;return {n,neg,pass:min>0n,min:String(min),den:String(den*Q*Q),pmin,signs:d.map(x=>x<0n?'-':'+').join(''),maxB:String(B.flat().map(abs).reduce((a,b)=>a>b?a:b))};
}
function ray(block,q,V10){let N=0n,K=0n,W=0n;for(let i=0;i<q.length;i++){let a=BigInt(q[i]);N+=a*a;K+=a*a*BigInt(block.T[i]);for(let j=0;j<q.length;j++)W+=a*BigInt(q[j])*BigInt(block.W[i][j])}return {N:String(N),K:String(K),W:String(W),E:[String(160n*K+BigInt(V10)*W),String(160n*N)]}}

