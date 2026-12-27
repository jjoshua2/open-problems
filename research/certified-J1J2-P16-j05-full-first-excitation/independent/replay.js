function groupBuild(pop,split=false){
const words=[],pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};for(let w=0;w<65536;w++)if(pc(w)===pop)words.push(w);
const site=(x,y)=>(x&3)+4*(y&3),bonds=[];for(let y=0;y<4;y++)for(let x=0;x<4;x++)for(let [dx,dy,t] of [[1,0,20],[0,1,20],[1,1,10],[-1,1,10]])bonds.push([site(x,y),site(x+dx,y+dy),t]);if(new Set(bonds.map(([a,b])=>[Math.min(a,b),Math.max(a,b)].join(','))).size!==64)throw Error("bonds");
const spec=[[0,split?['x','y','s']:['x','y'],1],[1,['y'],4],[2,['x','y'],2],[5,['s'],4],[6,['x'],4],[10,['x','y'],1]],out=[];
let total=0,stars=[];for(let [k,ops,star]of spec){let orbit=new Set;for(let s of [-1,1])for(let t of [-1,1]){orbit.add(site(s*(k%4),t*(k>>2)));orbit.add(site(s*(k>>2),t*(k%4)))}if(orbit.size!==star)throw Error("star");stars.push(...orbit)}
if(new Set(stars).size!==16||stars.length!==16)throw Error("star cover");
for(let [k,ops,star]of spec)for(let f=0;f<(pop===8?2:1);f++)for(let r=0;r<1<<ops.length;r++){
if(split&&(k!==0||f!==0||(r&3)!==0))continue;let transforms=[];for(let flip=0;flip<(pop===8?2:1);flip++)for(let a=0;a<1<<ops.length;a++)for(let ty=0;ty<4;ty++)for(let tx=0;tx<4;tx++){
let phase=(tx*(k&3)+ty*(k>>2)+2*f*flip+2*pc(a&r))&3,perm=[];for(let i=0;i<16;i++){let x=i&3,y=i>>2;for(let j=0;j<ops.length;j++)if(a>>j&1){if(ops[j]==='x')x=-x;else if(ops[j]==='y')y=-y;else [x,y]=[y,x]}perm.push(1<<site(x+tx,y+ty))}transforms.push({flip,phase,perm})}
let seen=new Uint8Array(65536),ix=new Int16Array(65536).fill(-1),ph=new Int8Array(65536),rep=[],norm=[];
for(let w of words){if(seen[w])continue;let map=new Map,bad=false;for(let t of transforms){let v=0;for(let b=w;b;b&=b-1){let j=31-Math.clz32(b&-b);v|=t.perm[j]}if(t.flip)v^=65535;if(map.has(v)&&map.get(v)!==t.phase)bad=true;map.set(v,t.phase)}for(let v of map.keys())seen[v]=1;if(bad)continue;let i=rep.length;rep.push(w);norm.push(map.size);for(let [v,z]of map){ix[v]=i;ph[v]=z}}
let n=rep.length;if(!n)continue;total+=n*star;let re=Array.from({length:n},()=>new Int32Array(n)),im=Array.from({length:n},()=>new Int32Array(n)),imag=false;
for(let i=0;i<n;i++){let x=rep[i],g=norm[i];for(let [a,b,t]of bonds){let flip=((x>>a)^(x>>b))&1;re[i][i]+=g*t*(flip?-1:1);if(flip){let y=x^(1<<a)^(1<<b),j=ix[y];if(j<0)continue;let p=ph[y],v=2*t*g;if(p&1)im[i][j]+=p===1?v:-v;else re[i][j]+=p===0?v:-v}}}
for(let i=0;i<n;i++)for(let j=0;j<n;j++){if(re[i][j]!==re[j][i]||im[i][j]!==-im[j][i])throw Error("hermitian");if(im[i][j])imag=true}
let m=imag?2*n:n,A=Array.from({length:m},()=>new Int32Array(m)),metric=Array.from({length:m},(_,i)=>norm[i%n]);for(let i=0;i<n;i++)for(let j=0;j<n;j++){A[i][j]=re[i][j];if(imag){A[i+n][j+n]=re[i][j];A[i+n][j]=im[i][j];A[i][j+n]=-im[i][j]}}
out.push({k,r,f,star,n,m,imag,A,metric,rep,ix,ph})}
if(total!==(split?199:words.length))throw Error("dimension");return{words,bonds,total,out}}
function verifyBlock(d,receipt,lift=[]){
let {A,metric,m,n,k,r,star,imag}=d,c=receipt.controls[0],cut=receipt.cut,F=c.F;
if((receipt.k!==undefined&&receipt.k!==k)||(receipt.r!==undefined&&receipt.r!==r)||(receipt.f!==undefined&&receipt.f!==d.f)||receipt.n!==n||receipt.m!==m||(receipt.star!==undefined&&receipt.star!==star)||(receipt.imag!==undefined&&receipt.imag!==imag)||F!==(imag?256:64)||receipt.reserveTicks!==4)throw Error("metadata");
let M=Array.from({length:m},(_,i)=>Float64Array.from(A[i],(v,j)=>100*v-(i===j?8*cut*metric[i]:0)+lift.reduce((s,w)=>s+w[i]*w[j],0))),P=M.map((r,i)=>Float64Array.from(r,(x,j)=>x-(i===j?32*metric[i]:0))),Q=Array.from({length:m},(_,i)=>new Int32Array(i+1));
 // right-looking Cholesky, same dyadic proposal only; exact integer residual thereafter
for(let k=0;k<m;k++){let v=Math.sqrt(P[k][k]);if(!(v>0))throw Error("pivot");P[k][k]=v;for(let i=k+1;i<m;i++)P[i][k]/=v;for(let i=k+1;i<m;i++)for(let j=k+1;j<=i;j++)P[i][j]-=P[i][k]*P[j][k]}
let max=0;for(let i=0;i<m;i++)for(let j=0;j<=i;j++){let z=Math.round(F*P[i][j]);Q[i][j]=z;max=Math.max(max,Math.abs(z))}
if(max!==c.max||m*max*max>=2**52)throw Error("factor bound");
let w=c.weighted?c.weighted.q.map(BigInt):Array(m).fill(1n),diag=Array(m).fill(0n),rows=Array(m).fill(0n),plain=Array(m).fill(0n),entries=0;for(let i=0;i<m;i++)for(let j=0;j<=i;j++){let z=0;for(let k=0;k<=j;k++)z+=Q[i][k]*Q[j][k];let r=M[i][j]*F*F-z;if(!Number.isSafeInteger(z)||!Number.isSafeInteger(r))throw Error("integer");let v=BigInt(r);if(i===j){diag[i]=v;rows[i]+=v*w[i];plain[i]+=v}else{v=v<0n?-v:v;rows[i]-=v*w[j];rows[j]-=v*w[i];plain[i]-=v;plain[j]-=v}entries++}
let mn=xs=>xs.reduce((a,b)=>a<b?a:b),p=mn(plain),ww=mn(rows);if(w.some(x=>x<=0n)||(ww>0n)!==receipt.pass||String(p)!==c.min||entries!==c.entries||!!c.unweighted!==(p>0n))throw Error("margin");if(c.weighted&&(String(ww)!==c.weighted.min||rows.some((v,i)=>String(v)!==c.weighted.rows[i])))throw Error("weighted row");
return{k,r,n,m,star,imag,entries,F,max,plain:String(p),weighted:String(ww),pass:ww>0n,weightedUsed:!!c.weighted,weightRows:rows.map(String)}
}
function trial(b,d,q){let v=Array(65536).fill(0n);for(let x of b.words){let i=d.ix[x];if(i>=0){if(d.ph[x]&1)throw Error("phase");v[x]=(d.ph[x]===0?1n:-1n)*BigInt(q[i])}}return v}
function ray(b,v){let N=0n,H=0n,links=0,plus=new Map;for(let x of b.words){let a=v[x];N+=a*a;let D=0n;for(let [i,j,t]of b.bonds){let f=((x>>i)^(x>>j))&1;D+=BigInt(t)*(f?-a:a);if(f){D+=2n*BigInt(t)*v[x^(1<<i)^(1<<j)];links++}}H+=a*D;for(let i=0;i<16;i++)if(!(x>>i&1)){let y=x|1<<i;plus.set(y,(plus.get(y)||0n)+a)}}return{N:String(N),H:String(H),plusNorm:String([...plus.values()].reduce((a,b)=>a+b*b,0n)),links}}
function pure(b,v){for(let s=1;s<=8;s++){let lam=BigInt(s*(s+1)),next=Array(65536).fill(0n);for(let x of b.words){let z=(8n-lam)*v[x];for(let i=0;i<16;i++)if(x>>i&1)for(let j=0;j<16;j++)if(!(x>>j&1))z+=v[x^(1<<i)^(1<<j)];next[x]=z}v=next}return v}


module.exports={groupBuild,verifyBlock,trial,ray,pure};