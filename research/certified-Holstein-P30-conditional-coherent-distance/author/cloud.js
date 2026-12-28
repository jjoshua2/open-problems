function cloud(sp,qs){
const N=30,G=sp.G,top=5n*29n,mask=(1n<<150n)-1n,p=Array.from({length:N},(_,j)=>1n<<BigInt(5*j)),l=w=>(w>>5n)|((w&31n)<<top),r=w=>((w<<5n)&mask)|(w>>top);
let words=[0n],ix=new Map([[0n,0]]),levels=[1],start=0;for(let depth=1;depth<=G;depth++){let end=words.length;for(let i=start;i<end;i++){let w=words[i];for(let y of [l(w),r(w),w+1n,...(w&31n?[w-1n]:[])])if(!ix.has(y)){ix.set(y,words.length);words.push(y)}}start=end;levels.push(words.length)}if(words.length!==qs.length||JSON.stringify(levels)!==JSON.stringify(sp.row.levels))throw Error("levels");
let F=[1n];for(let i=1;i<=G+1;i++)F.push(F.at(-1)*BigInt(i));
let q=qs.map(BigInt),Z=0n,M=0n,M2=0n,A=Array(N).fill(0n),H=Array(G+1).fill(0n),links=0;
for(let i=0;i<words.length;i++){let w=words[i],x=w,n=0n,fac=1n,occ=[];for(let j=0;x;j++,x>>=5n){let k=x&31n;if(k){n+=k;fac*=F[Number(k)];occ.push([j,k])}}if(F.at(-1)%fac)throw Error("factorial");let v=F.at(-1)/fac,t=v*q[i]*q[i];Z+=t;M+=t*n;M2+=t*n*n;H[Number(n)]+=t;for(let [j,k] of occ){let a=ix.get(w-p[j]);if(a!==undefined){A[j]+=v*k*q[i]*q[a];links++}}}
if(Z!==BigInt(sp.row.Z)||H.reduce((s,x)=>s+x,0n)!==Z)throw Error("norm");return {tag:sp.tag,levels,Z:String(Z),M:String(M),M2:String(M2),A:A.map(String),countHist:H.map(String),links}
}return cloud;