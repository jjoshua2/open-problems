function mat(h){let n=4,nu=Math.ceil((n-h)/2),nd=Math.floor((n-h)/2),basis=[],ix=new Map();for(let m=0;m<256;m++){let u=0,d=0,bad=false;for(let i=0;i<n;i++){let x=(m>>(2*i))&3;if(x===3)bad=true;if(x===1)u++;if(x===2)d++}if(!bad&&u===nu&&d===nd){ix.set(m,basis.length);basis.push(m)}}let N=basis.length,K=Array.from({length:N},()=>Array(N).fill(0)),X=K.map(r=>r.slice()),P=K.map(r=>r.slice()),E=[[0,1,1],[2,3,1],[0,2,2],[1,3,2]];function pop(m){let z=0;for(;m;m&=m-1)z++;return z}
for(let a=0;a<N;a++){let m=basis[a];for(let [i,j,w] of E){let u=m>>(2*i)&3,v=m>>(2*j)&3;if(u*v===2){X[a][a]-=w;let z=m^(3<<(2*i))^(3<<(2*j));X[ix.get(z)][a]+=w}for(let [s,t] of [[i,j],[j,i]])if((m>>(2*s)&3)&&!(m>>(2*t)&3)){let sp=(m>>(2*s)&3)===1?0:1,from=2*s+sp,to=2*t+sp,z=m^(1<<from),sign=(-1)**(pop(m&((1<<from)-1))+pop(z&((1<<to)-1)));z^=1<<to;K[ix.get(z)][a]-=4*w*sign}}
if(h===1)for(let b=0;b<N;b++){let z=basis[b],same=true;for(let i=0;i<n;i++)if(Boolean(m>>(2*i)&3)!==Boolean(z>>(2*i)&3))same=false;if(same)P[a][b]=1}}
return {h,basis,K,X,P}}
function pos(A){let M=A.map(r=>r.map(BigInt)),d=1n,marg=[];for(let k=0;k<M.length;k++){let p=M[k][k];if(p<=0n)return {pass:false,k,p:String(p)};marg.push(String(p));for(let i=k+1;i<M.length;i++)for(let j=k+1;j<M.length;j++){let z=M[i][j]*p-M[i][k]*M[k][j];if(z%d)throw Error("division");M[i][j]=z/d}d=p}return {pass:true,last:marg.at(-1),pivots:marg.length}}
function cert(A,bound,scale=8,D=1000000){let n=A.length,M=A.map((r,i)=>r.map((x,j)=>BigInt(x)*BigInt(D)-(i===j?BigInt(bound)*BigInt(scale):0n)));return pos(M)}
function ray(A,q){let N=0n,H=0n;for(let i=0;i<q.length;i++){N+=BigInt(q[i])**2n;for(let j=0;j<q.length;j++)H+=BigInt(A[i][j])*BigInt(q[i])*BigInt(q[j])}return {N:String(N),H:String(H),val:Number(H)/Number(N)/8}}
function screen(A){let n=A.length,q=Float64Array.from({length:n},(_,i)=>Math.cos(i*1.21)+.1),r=new Float64Array(n),s=Math.max(...A.map(t=>t.reduce((a,b)=>a+Math.abs(b),0)))+1;for(let it=0;it<900;it++){let max=0;for(let i=0;i<n;i++){let z=s*q[i];for(let j=0;j<n;j++)z-=A[i][j]*q[j];r[i]=z;max=Math.max(max,Math.abs(z))}for(let i=0;i<n;i++)r[i]/=max;[q,r]=[r,q]}let v=Array.from(q,x=>Math.round(x*1e7));return {v,...ray(A,v)}}
function spinCert(A,P,low,high){const D=1000000n;return pos(A.map((r,i)=>r.map((x,j)=>3n*D*BigInt(x)-(i===j?3n*8n*BigInt(low):0n)-8n*BigInt(high-low)*BigInt(P[i][j]))))}

function verify(w){
 let output=[],poly={},local=[];
 for(let h=0;h<=2;h++){let {basis,K,X,P}=mat(h),n=basis.length,A=K.map((r,i)=>r.map((x,j)=>x+X[i][j]));for(let M of [K,X,A])for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(M[i][j]!==M[j][i])throw Error("Hermitian");
 let rows={h,n};for(let [name,M] of [["K",K],["X",X],["H",A]]){let item=w[h][name],z=cert(M,item.b),r=ray(M,item.v);if(!z.pass||BigInt(r.H)*1000000n<8n*BigInt(r.N)*BigInt(item.b))throw Error("cert");rows[name]={b:item.b,ray:r,pivots:z.pivots};}
 if(h===1){
 const mul=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,v,i)=>s+v*B[i][j],0))),sub=(A,c)=>A.map((r,i)=>r.map((v,j)=>v-(i===j?c:0))),K2=mul(K,K),Q=P.map((r,i)=>r.map((v,j)=>(i===j?3:0)-v)),eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b),zero=A=>A.flat().every(x=>x===0);
 if(!eq(mul(P,P),P.map(r=>r.map(x=>3*x)))||!eq(mul(P,K),mul(K,P))||!eq(mul(P,X),mul(X,P)))throw Error("spin projector");
 if(!zero(mul(mul(sub(K2,112),sub(K2,48)),Q))||!zero(mul(mul(sub(K2,144),sub(K2,16)),P)))throw Error("spectrum polynomial");
 let masks=basis.map(m=>Array.from({length:4},(_,i)=>i).find(i=>!(m>>(2*i)&3))),loops=[];for(let i=0;i<n;i++)if(masks[i]===0){let j=i,sign=1;for(let h of [1,3,2,0]){let z=K.map((r,k)=>masks[k]===h&&r[j]!==0?k:-1).filter(k=>k>=0);if(z.length!==1)throw Error("hop");sign*=Math.sign(K[z[0]][j]);j=z[0]}loops.push([i,j,sign])}
 if(loops.length!==3||loops.some(([i,j,s])=>i===j||s!==1)||new Set(loops.map(x=>x[1])).size!==3)throw Error("cycle");
 if(!spinCert(K,P,-1322876,-1500001).pass||!spinCert(X,P,-591507,-1).pass||spinCert(K,P,-1322875,-1500001).pass||spinCert(X,P,-591506,-1).pass)throw Error("spin cert");
 rows.spinFloor=-1914383;poly={loops,low:"(K8^2-112)(K8^2-48)=0",high:"(K8^2-144)(K8^2-16)=0"};
 }
 local.push(rows);}
 for(let L of [11,13]){let floor={scalar:Infinity,spin:Infinity,coupled:Infinity},sep={scalar:Infinity,spin:Infinity,coupled:Infinity},masks=0,sepMasks=0;for(let i=0;i<2*L;i++)for(let j=i+1;j<2*L;j++){masks++;let h=[0,0,0];for(let t=0;t<L;t++){let F=[2*t,2*t+1,2*((t+1)%L),2*((t+1)%L)+1];h[Number(F.includes(i))+Number(F.includes(j))]++}if(h[1]+2*h[2]!==4)throw Error("cover");let v={scalar:0,spin:0,coupled:0};for(let p=0;p<=2;p++){let a=local[p];v.scalar+=h[p]*(p===0?a.X.b:a.K.b+a.X.b);v.spin+=h[p]*(p===1?a.spinFloor:p===0?a.X.b:a.K.b+a.X.b);v.coupled+=h[p]*a.H.b}for(let k of Object.keys(v)){floor[k]=Math.min(floor[k],v[k]);if(h[2]===0)sep[k]=Math.min(sep[k],v[k])}if(h[2]===0)sepMasks++}
 let prior=L===11?-13221625:-15151725;let r0=local[0].H.ray,r1=local[1].H.ray,ceilNum=BigInt(L-4)*BigInt(r0.H)*BigInt(r1.N)+4n*BigInt(r1.H)*BigInt(r0.N),ceilDen=8n*BigInt(r0.N)*BigInt(r1.N);if(ceilNum*1000000n>=BigInt(prior)*ceilDen)throw Error('fixed cover ceiling');if(floor.coupled>=prior||floor.spin<=floor.scalar||sep.spin<=sep.scalar)throw Error("nonwin");output.push({L,masks,sepMasks,floor,sep,prior,fixedCoverCeiling:[String(ceilNum),String(ceilDen)]});}
 return {local,poly,output};
}
