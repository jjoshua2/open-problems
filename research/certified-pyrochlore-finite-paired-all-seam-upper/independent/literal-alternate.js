function literal(W,rows){
let out=[];
for(let [N,a,b] of [[48,0,3],[64,4,5]]){
let c=W.cases.find(x=>x.N===N),A=c.tiles[a],B=c.tiles[b],r=rows.find(x=>x.N===N).records.find(x=>x.a===a&&x.b===b),n=A.n+B.n,mask=(1<<A.n)-1,den=BigInt(r.choices.all.best.den),K=r.seams.map(x=>[x.i,x.j+A.n]),H=[...A.edges,...B.edges.map(([i,j])=>[i+A.n,j+A.n]),...K];
let qa=new Map(A.states.map((s,i)=>[s,BigInt(A.q[i])])),qb=new Map(B.states.map((s,i)=>[s,BigInt(B.q[i])])),q=m=>(qa.get(m&mask)||0n)*(qb.get(m>>>A.n)||0n),states=[],m=(1<<(n/2))-1,lim=1<<n;
while(m<lim){states.push(m);let c=m&-m,t=m+c;m=(((t^m)>>>2)/c|0)|t}
let idx=new Int32Array(lim).fill(-1);states.forEach((m,i)=>idx[m]=i);let f=states.map(m=>{let diag=0,val=0n;for(let [i,j] of K){let anti=((m>>i)^(m>>j))&1;diag+=anti?-1:1;if(anti)val+=q(m^(1<<i)^(1<<j))*2n}return(den-BigInt(diag))*q(m)-val});
let norm=0n,E=0n,nz=0;for(let i=0;i<f.length;i++){let v=f[i],m=states[i];if(v!==f[f.length-1-i]*BigInt(A.parity*B.parity))throw Error('parity');if(v)nz++;norm+=v*v;for(let [a,b] of H){let anti=((m>>a)^(m>>b))&1;E+=anti?-v*v:v*v;if(anti){let j=idx[m^(1<<a)^(1<<b)];if(j>i)E+=4n*v*f[j]}}}
if(String(norm)!==r.choices.all.best.norm||String(E)!==r.choices.all.best.energyNum)throw Error('literal');
out.push({N,a,b,den:String(den),nonzero:nz,norm:String(norm),rawEnergy:String(E),H:H.length,K:K.length})
}
return out
}