
function verify(local,author){
const D=10n**12n,fl=(a,b)=>a/b-(a<0n&&a%b?1n:0n),ce=(a,b)=>-fl(-a,b),out=[];
for(let r of local){let k=r.k,mu=BigInt(r.mu),g=r.g==='4'?4n:316227766017n,gd=r.g==='4'?1n:100000000000n,c=g*g,d=5n*gd*gd,u=2n*c-d;if(r.g==='4'?(k!==4||mu!==5n):(k!==5||mu!==-6n))throw Error('profile');
let min=(field)=>{let z=null;for(let t of r.all[k-1]){let a=BigInt(t[field])*BigInt(k)*20n-D*BigInt(k-1)*mu*BigInt(t.a+t.b),v=fl(a,BigInt(k)*20n);if(z===null||v<z)z=v}return z};let O=min('old'),M=min('full');if(String(O)!==r.oldmins[k-1]||String(M)!==r.mins[k-1])throw Error('local minima');if(u*20n<=2n*mu*d)throw Error('slope');
for(let N of [32,504]){let V=Array(N).fill(0),E=Array(N).fill(0),seams=0;let phys=Array.from({length:N},(_,i)=>i===N-1?-1:1);if(phys.reduce((a,b)=>a*b,1)!==-1)throw Error('AP');for(let start=0;start<N;start++){let path=Array.from({length:k},(_,j)=>(start+j)%N),phase=[1];if(new Set(path).size!==k)throw Error('repeat');for(let i=0;i<k;i++){let x=path[i];V[x]++;if(i===k-1)continue;let y=path[i+1],sign=phys[x];if((x+y)%2!==1)throw Error('bipartite');E[x]++;phase.push(phase[i]*sign);if(phase[i]*phase[i+1]*sign!==1)throw Error('window gauge');if(sign<0)seams++}}
if(V.some(x=>x!==k)||E.some(x=>x!==k-1)||seams!==k-1)throw Error('coverage');
let U=BigInt(r.g==='4'?(N===32?-194921700806017n:-3071191627355485n):(N===32?-123985209529344n:-1952647919020512n)),rows=[];
for(let m=0;m<=N/2;m++){let p=BigInt(N/2-m),base=-ce(D*(BigInt(N)*c+p*u),d)+fl(D*mu*p,10n),old=base+fl(BigInt(N)*O,BigInt(k-1)),L=base+fl(BigInt(N)*M,BigInt(k-1));rows.push({m,L:String(L),old:String(old),gain:String(L-old),gap:String(L-U),oldgap:String(old-U)})}
let oldth=rows.findIndex(x=>BigInt(x.oldgap)>0n),th=rows.findIndex(x=>BigInt(x.gap)>0n);if(oldth<=th||rows[th-1].gap[0]!=='-'||rows.slice(th).some(x=>BigInt(x.gap)<=0n))throw Error('threshold');let full={g:r.g,N,k,mu:r.mu,U:String(U),oldth,th,rows};let expected=author.find(x=>x.g===r.g&&x.N===N);if(JSON.stringify(full)!==JSON.stringify(expected))throw Error('exact rows');out.push({g:r.g,N,k,mu:r.mu,O:String(O),M:String(M),seams,oldth,th,pass:rows[th],prev:rows[th-1],rows})}}
return out;
}

const fs=require('fs'),local=JSON.parse(fs.readFileSync(process.argv[2],'utf8')),author=JSON.parse(fs.readFileSync(process.argv[3],'utf8')),r=verify(local,author);if(r.reduce((a,x)=>a+x.rows.length,0)!==540)throw Error('coverage');console.log(JSON.stringify(r,null,2));