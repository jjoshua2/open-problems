function build(A,n){
const pc=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24},parity=x=>pc(x)&1;
let localD=new Int32Array(65536),groups=new Map,Z=[];for(let [type,h,z,c]of A.coeff){let S=z.reduce((m,i)=>m|(1<<i),0);if(type==="Z")Z.push([S,c]);else{let key=h.join(',');if(!groups.has(key))groups.set(key,{i:h[0],j:h[1],t:[]});groups.get(key).t.push([S,c])}}
let loc=[...groups.values()];for(let m=0;m<65536;m++){let v=0;for(let [S,c]of Z)v+=parity(m&S)?-c:c;localD[m]=v}
for(let e of loc){e.cache=new Int32Array(65536);let between=((1<<e.j)-1)^((1<<(e.i+1))-1);for(let m=0;m<65536;m++)if(((m>>e.i)^(m>>e.j))&1){let v=0;for(let [S,c]of e.t)v+=parity(m&S)?-c:c;e.cache[m]=parity(m&between)?v:-v}}
let map=new Map;for(let offset of [0,4])for(let e of loc){let i=e.i+offset,j=e.j+offset,key=i+','+j;if(!map.has(key))map.set(key,{i,j,entries:[]});map.get(key).entries.push([offset,e.cache]);}let edges=[...map.values()];if(edges.length!==31)throw Error("edges");
let states=[],ix=new Int32Array(1<<20).fill(-1);for(let m=0;m<1<<20;m++)if(pc(m)===n){ix[m]=states.length;states.push(m)}
let D=states.length,diag=new Int32Array(D),start=new Int32Array(D+1),target=new Int32Array(D*31),val=new Int32Array(D*31),count=0;
for(let i=0;i<D;i++){let m=states[i],lo=m&65535,hi=m>>>4;diag[i]=localD[lo]+localD[hi];start[i]=count;for(let e of edges)if(((m>>e.i)^(m>>e.j))&1){let v=0;for(let [off,c]of e.entries)v+=c[off?hi:lo];if(v){target[count]=ix[m^(1<<e.i)^(1<<e.j)];val[count++]=v}}}start[D]=count;
return {D,diag,start,target,val,states,ix,count,pc}
}
function propose(M,steps){
let {D,diag,start,target,val,states}=M;function mv(q,w){for(let i=0;i<D;i++){let z=diag[i]*q[i];for(let j=start[i];j<start[i+1];j++)z+=val[j]*q[target[j]];w[i]=z/1e6}}
let dot=(a,b)=>{let s=0;for(let i=0;i<D;i++)s+=a[i]*b[i];return s};function seed(){let q=Float64Array.from(states,m=>Math.sin(m*1.23456789)+Math.cos(m*.1234567)),norm=Math.sqrt(dot(q,q));for(let i=0;i<D;i++)q[i]/=norm;return q}
let q=seed(),prev=new Float64Array(D),w=new Float64Array(D),alpha=[],beta=[],last=0;
for(let t=0;t<steps;t++){mv(q,w);let a=dot(q,w);alpha.push(a);for(let i=0;i<D;i++)w[i]-=a*q[i]+last*prev[i];let b=Math.sqrt(dot(w,w));beta.push(b);if(!Number.isFinite(b)||b<1e-13)break;for(let i=0;i<D;i++)w[i]/=b;[prev,q,w]=[q,w,prev];last=b}
let L=alpha.length,T=Array.from({length:L},(_,i)=>Float64Array.from({length:L},(_,j)=>i===j?alpha[i]:Math.abs(i-j)===1?beta[Math.min(i,j)]:0)),U=Array.from({length:L},(_,i)=>Float64Array.from({length:L},(_,j)=>i===j?1:0));
for(let it=0;it<100*L*L;it++){let mx=0,p=0,r=1;for(let i=0;i<L;i++)for(let j=i+1;j<L;j++)if(Math.abs(T[i][j])>mx){mx=Math.abs(T[i][j]);p=i;r=j}if(mx<1e-11)break;let phi=.5*Math.atan2(2*T[p][r],T[r][r]-T[p][p]),c=Math.cos(phi),s=Math.sin(phi),a=T[p][p],b=T[r][r],v=T[p][r];T[p][p]=c*c*a-2*c*s*v+s*s*b;T[r][r]=s*s*a+2*c*s*v+c*c*b;T[p][r]=T[r][p]=0;for(let i=0;i<L;i++){if(i!==p&&i!==r){let x=T[i][p],y=T[i][r];T[i][p]=T[p][i]=c*x-s*y;T[i][r]=T[r][i]=s*x+c*y}let x=U[i][p],y=U[i][r];U[i][p]=c*x-s*y;U[i][r]=s*x+c*y}}
let k=0;for(let i=1;i<L;i++)if(T[i][i]<T[k][k])k=i;let coeff=U.map(x=>x[k]),ritz=new Float64Array(D);q=seed();prev.fill(0);w.fill(0);last=0;
for(let t=0;t<L;t++){for(let i=0;i<D;i++)ritz[i]+=coeff[t]*q[i];if(t===L-1)break;mv(q,w);for(let i=0;i<D;i++)w[i]=(w[i]-alpha[t]*q[i]-last*prev[i])/beta[t];[prev,q,w]=[q,w,prev];last=beta[t]}
let norm=Math.sqrt(dot(ritz,ritz));return {Q:Int32Array.from(ritz,x=>Math.round(x/norm*1e9)),ritz:T[k][k]*1e6}
}
function ray(M,Q){let {D,diag,start,target,val}=M,N=0n,H=0n;for(let i=0;i<D;i++){let a=BigInt(Q[i]);N+=a*a;if(!a)continue;H+=BigInt(diag[i])*a*a;for(let j=start[i];j<start[i+1];j++)H+=BigInt(val[j])*a*BigInt(Q[target[j]])}return {N:String(N),H:String(H),site:1+Number(H)/Number(N)/9600000}}
function reflect(m,g,n){let r=0,s=1,rev=[0,8,4,12,2,10,6,14,1,9,5,13,3,11,7,15],p=0;for(let y=0;y<5;y++){let v=(m>>>(4*y))&15,k=((v&1)+((v>>1)&1)+((v>>2)&1)+((v>>3)&1));p^=(k*(k-1)/2)&1;r|=((g&1)?rev[v]:v)<<(4*((g&2)?4-y:y));}if(g&1)s*=p?-1:1;if(g&2)s*=((n*(n-1)/2)^p)&1?-1:1;if(g&4){if(n!==10)throw Error("PH");let a=(r>>>4)&15,b=(r>>>12)&15,k=0;for(let j=0;j<4;j++)k+=(a>>j&1)+(b>>j&1);s*=k%2?-1:1;r^=(1<<20)-1}return [r,s]}
function compress(M,Q,n){let {D,states,ix,pc}=M,G=n===10?8:4,chi=(p,g)=>pc(p&g)%2?-1:1,weights=new Float64Array(G);
for(let i=0;i<D;i++){let m=states[i],orb=Array.from({length:G},(_,g)=>reflect(m,g,n));if(orb.some(([u])=>u<m))continue;let size=new Set(orb.map(x=>x[0])).size;for(let p=0;p<G;p++){let z=0;for(let g=0;g<G;g++)z+=orb[g][1]*chi(p,g)*Q[ix[orb[g][0]]];weights[p]+=size*z*z}}
let p=0;for(let i=1;i<G;i++)if(weights[i]>weights[p])p=i;let C=[],v=new Float64Array(D),orbits=0;for(let i=0;i<D;i++){let m=states[i],orb=Array.from({length:G},(_,g)=>reflect(m,g,n));if(orb.some(([u])=>u<m))continue;orbits++;let z=0;for(let g=0;g<G;g++)z+=orb[g][1]*chi(p,g)*Q[ix[orb[g][0]]];if(!z)continue;let seen=new Map;for(let g=0;g<G;g++){let [u,s]=orb[g],w=s*chi(p,g)*z;if(seen.has(u)&&seen.get(u)!==w)throw Error("stabilizer");seen.set(u,w);v[ix[u]]=w}C.push([m,z])}
return {p,G,orbits,C,weights:[...weights],...ray(M,v)}
}
function reconstruct(M,n,p,C){let G=n===10?8:4,chi=(g)=>M.pc(p&g)%2?-1:1,v=new Float64Array(M.D),seen=new Set;for(let [m,z]of C){if(!Number.isSafeInteger(z)||!z||M.ix[m]<0||seen.has(m))throw Error("coeff");for(let g=0;g<G;g++){let [u,s]=reflect(m,g,n);if(u<m||M.ix[u]<0)throw Error("orbit");let j=M.ix[u],w=chi(g)*s*z;if(v[j]!==0&&v[j]!==w)throw Error("orbit sign");v[j]=w;seen.add(u)}}return ray(M,v)}