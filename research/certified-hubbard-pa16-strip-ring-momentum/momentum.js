function hubbard(L=8,shift16=944){
const strip=L===8;if(!strip&&L!==4)throw Error('L');
const Np=L/2,nscale=strip?4:8,pc=x=>{let k=0;while(x){x&=x-1;k++}return k},states=[],rank=new Int16Array(1<<L).fill(-1);for(let x=0;x<1<<L;x++)if(pc(x)===Np){rank[x]=states.length;states.push(x)}let Q=states.length,N=Q*Q,E=[];
if(strip){for(let x=0;x<4;x++)for(let y=0;y<2;y++)E.push([2*x+y,2*((x+1)%4)+y,4,x===3?-1:1]);for(let x=0;x<4;x++)E.push([2*x,2*x+1,6,1])}else for(let x=0;x<4;x++)E.push([x,(x+1)%4,2,1]);
const trSingle=x=>{let wrap=strip?pc(x&192):pc(x&8),shift=strip?2:1,y=((x<<shift)&((1<<L)-1))|(x>>(L-shift)),s=(wrap*(Np-wrap))%2?-1:1;if(strip&&wrap%2)s=-s;return[rank[y],s]},ts=states.map(trSingle),trans=k=>{let i=Math.floor(k/Q),j=k%Q;return[ts[i][0]*Q+ts[j][0],ts[i][1]*ts[j][1]]};
const hops=states.map(x=>{let a=[];for(let [u,v,t,bc]of E){if((x>>u&1)===(x>>v&1))continue;let j=Math.min(u,v),k=Math.max(u,v),par=pc(x&(((1<<k)-1)^((1<<(j+1))-1)))%2;if(bc!==1&&bc!==-1)throw Error('bc');a.push([rank[x^(1<<u)^(1<<v)],-t*bc*(par?-1:1)])}return a});
function col(k){let i=Math.floor(k/Q),j=k%Q,d=pc(states[i]&states[j]),diag=strip?14*d-28:4*d-4,o=new Map([[k,diag]]);for(let[t,v]of hops[i])o.set(t*Q+j,v);for(let[t,v]of hops[j])o.set(i*Q+t,v);return o}
let transOK=0;for(let k=0;k<N;k++){let [t,sgn]=trans(k),z=col(t),x=col(k);if(x.size!==z.size||[...x].some(([j,v])=>{let[tj,s]=trans(j);return z.get(tj)!==s*sgn*v}))throw Error('commutation');transOK++}
let rep=new Int32Array(N).fill(-1),pow=new Int8Array(N),sign=new Int8Array(N),orbits=[];
for(let k=0;k<N;k++)if(rep[k]<0){let j=k,s=1,seq=[],idx=orbits.length;do{if(rep[j]>=0)throw Error('orbit');rep[j]=idx;pow[j]=seq.length;sign[j]=s;seq.push(j);let[z,g]=trans(j);j=z;s*=g;}while(j!==k);if(4%seq.length||s**(4/seq.length)!==1)throw Error('T4');orbits.push({seq,s})}
const root=[[1,0],[0,1],[-1,0],[0,-1]],pmod=x=>(x%4+4)%4;let blocks=[];
for(let kk of [0,1,2]){let active=orbits.map((o,i)=>({o,i})).filter(({o})=>root[(kk*o.seq.length)%4][0]===o.s),idx=new Int32Array(orbits.length).fill(-1),M=active.length;active.forEach((a,i)=>idx[a.i]=i);let ar=new Int32Array(M*M),ai=new Int32Array(M*M),g=active.map(({o})=>o.seq.length);
for(let a=0;a<M;a++)for(let r=0;r<active[a].o.seq.length;r++){let k=active[a].o.seq[r],sk=sign[k];for(let[j,v]of col(k)){let b=idx[rep[j]];if(b<0)continue;let ph=root[pmod(kk*(pow[j]-r))],p=b*M+a;ar[p]+=v*sk*sign[j]*ph[0];ai[p]+=v*sk*sign[j]*ph[1]}}
let nnz=0;for(let i=0;i<M;i++)for(let j=0;j<M;j++){let p=i*M+j,q=j*M+i;if(ar[p]!==ar[q]||ai[p]!==-ai[q])throw Error('Hermitian');if(ar[p]||ai[p])nnz++}
const factorScale=65536,gramD=factorScale**2,pen=strip?1/4:1/32,shift=shift16/16;
let xr=new Float64Array(M*M),xi=new Float64Array(M*M),min=Infinity;
for(let i=0;i<M;i++){let ii=i*M;for(let j=0;j<=i;j++){let jj=j*M,p=ii+j,r=ar[p]+(i===j?shift*g[i]-pen:0),s=ai[p];for(let k=0;k<j;k++){let a=xr[ii+k],b=xi[ii+k],c=xr[jj+k],d=xi[jj+k];r-=a*c+b*d;s-=b*c-a*d}if(i===j){if(!(r>0))return {status:'numeric-fail',L,kk,i,r,shift16,blocks};min=Math.min(min,r);xr[p]=Math.sqrt(r)}else{xr[p]=r/xr[jj+j];xi[p]=s/xr[jj+j]}}}
let qr=new Int32Array(M*M),qi=new Int32Array(M*M),max=0;for(let i=0;i<qr.length;i++){let a=Math.round(xr[i]*factorScale),b=Math.round(xi[i]*factorScale);if(!Number.isSafeInteger(a)||!Number.isSafeInteger(b)||Math.abs(a)>=2**31||Math.abs(b)>=2**31)throw Error('factor');qr[i]=a;qi[i]=b;max=Math.max(max,Math.abs(a),Math.abs(b))}if(2*max*max*M>2**52)throw Error('gram safety');
let diag=new Float64Array(M),off=new Float64Array(M);for(let i=0;i<M;i++){let ii=i*M;for(let j=0;j<=i;j++){let jj=j*M,p=ii+j,r=0,s=0;for(let k=0;k<=j;k++){let a=qr[ii+k],b=qi[ii+k],c=qr[jj+k],d=qi[jj+k];r+=a*c+b*d;s+=b*c-a*d}let rr=ar[p]*gramD+(i===j?shift16*g[i]*(gramD/16):0)-r,ss=ai[p]*gramD-s;if(!Number.isSafeInteger(rr)||!Number.isSafeInteger(ss))throw Error('integer residual');if(i===j){if(ss)throw Error('imag diag');diag[i]=rr}else{let a=Math.abs(rr)+Math.abs(ss);off[i]+=a;off[j]+=a}}}
let margin=Infinity,row=-1;for(let i=0;i<M;i++){if(!Number.isSafeInteger(off[i]))throw Error('sum');let d=diag[i]-off[i];if(d<margin){margin=d;row=i}}if(margin<=0)return {status:'residual-fail',L,kk,M,margin,min,max,row,shift16,blocks};blocks.push({kk,M,nnz,minProposalPivot:min,maxFactor:max,margin,row,gramD,gmax:Math.max(...g),shift16})
}
let sum=blocks.reduce((s,b)=>s+b.M*(b.kk===1?2:1),0);if(sum!==N)throw Error('complete');return{status:'PASS',L,N,Q,edges:E,transOK,orbitSizes:Object.fromEntries([1,2,4].map(n=>[n,orbits.filter(x=>x.seq.length===n).length])),sum,blocks,nscale};
}
module.exports=hubbard;