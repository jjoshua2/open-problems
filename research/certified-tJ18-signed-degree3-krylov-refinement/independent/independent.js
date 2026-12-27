const ck=(v,m)=>{if(!v)throw Error(m)},pc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0F0F0F0F)*0x01010101)>>>24};
function graph(N){let X=N===16?4:6,Y=N===16?4:3,v=[];for(let y=0;y<Y;y++)for(let x=0;x<X;x++)v.push([x,y]);let mod=x=>(x%6+6)%6,id=(x,y)=>N===16?x+':'+y:mod(x+y)+':'+mod(x-y),ids=new Map(v.map(([x,y],i)=>[id(x,y),i]));ck(ids.size===N,'vertices');let set=new Set;
 for(let [i,[x,y]]of v.entries())for(let [dx,dy]of [[1,0],[-1,0],[0,1],[0,-1]]){let j=ids.get(id(x+dx,y+dy));if(j!==undefined){ck(i!==j&&((v[i][0]+v[i][1]+v[j][0]+v[j][1])%2===1),'bipartite');set.add(Math.min(i,j)+':'+Math.max(i,j))}}
 let E=[...set].map(k=>k.split(':').map(Number));ck(E.length===(N===16?24:36),'edges');return{v,E}
}
function seam(seed){let {v,E}=graph(18),tile=i=>Math.floor(v[i][0]/3)*9+v[i][0]%3+3*v[i][1];E=E.map(([a,b])=>[tile(a),tile(b)]);let intra=E.filter(([a,b])=>Math.floor(a/9)===Math.floor(b/9)),cross=E.length-intra.length;ck(intra.length===24&&cross===12,'tile edges');
const F=2**18,mask=F-1,gauge=(u,d)=>{let p=0;for(let i=0;i<18;i++)if(d&(1<<i))p^=pc(u&(~((1<<(i+1))-1)))&1;return p?-1:1};
let holes=[],hindex=new Int32Array(F).fill(-1);for(let a=0;a<18;a++)for(let b=a+1;b<18;b++){let h=(1<<a)|(1<<b);hindex[h]=holes.length;holes.push({h,a,b,low:(1<<a)-1,mid:((1<<b)-1)^((1<<(a+1))-1),high:mask^((1<<(b+1))-1)})}
let rank=new Int32Array(65536).fill(-1),words=[];for(let x=0;x<65536;x++)if(pc(x)===8){rank[x]=words.length;words.push(x)}let n=words.length,dim=holes.length*n;ck(n===12870&&dim===1969110,'dimension');
function index(u,d){let h=hindex[mask^(u|d)];if(h<0)throw Error('hole rank');let {low,mid,high}=holes[h],z=(u&low)|((u&mid)>>>1)|((u&high)>>>2),k=rank[z];if(k<0)throw Error('up rank');return h*n+k}
let Uword=new Uint32Array(dim),Dword=new Uint32Array(dim);for(let h=0;h<holes.length;h++){let {a,b}=holes[h],low=(1<<a)-1,mid=((1<<(b-1))-1)^low,high=65535^((1<<(b-1))-1),o=mask^holes[h].h;for(let j=0;j<n;j++){let x=words[j],u=(x&low)|((x&mid)<<1)|((x&high)<<2),d=o^u,k=h*n+j;Uword[k]=u;Dword[k]=d;ck(index(u,d)===k,'rank inverse')}}
let B=[];for(let h=0;h<9;h++)for(let u=0;u<512;u++)if(!(u&(1<<h))&&pc(u)===4){let d=511^(1<<h)^u;B.push([u,d,gauge(u,d)])}
ck(B.length===630&&seed.length===630,'seed dim');let q=seed.map(x=>Math.floor((x+500000)/1000000));ck(q.every(x=>Number.isSafeInteger(x)&&Math.abs(x)<=1000),'seed bound');
let A=new Float64Array(dim),C=new Float64Array(dim),touched=new Uint8Array(dim),countA=0,maxA=0;
for(let i=0;i<B.length;i++)for(let j=0;j<B.length;j++){let z=q[i]*q[j]*B[i][2]*B[j][2];if(!z)continue;let u=B[i][0]+512*B[j][0],d=B[i][1]+512*B[j][1],k=index(u,d);ck(!A[k],'product duplicate');A[k]=z;countA++;maxA=Math.max(maxA,Math.abs(z))}
let ed=E.map(([i,j])=>{let a=Math.min(i,j),b=Math.max(i,j),f=(1<<a)|(1<<b),bt=((1<<b)-1)^((1<<(a+1))-1);return[1<<a,1<<b,f,bt]});
function action(k,fn){let u=Uword[k],d=Dword[k],o=u|d,diag=0;for(let [a,b,f,bt]of ed){let oa=o&a,ob=o&b;if(Boolean(oa)!==Boolean(ob)){let occupied=oa?a:b,sign=pc(o&bt)%2?5:-5;if(u&occupied)fn(index(u^f,d),sign);else fn(index(u,d^f),sign)}else if(oa&&ob&&Boolean(u&a)!==Boolean(u&b)){diag--;fn(index(u^f,d^f),1)}}if(diag)fn(k,diag)}
let touchedN=0;for(let k=0;k<dim;k++)if(A[k]){let z=A[k];action(k,(l,w)=>{C[l]+=z*w;if(!touched[l]){touched[l]=1;touchedN++}})}

let moments=[],maxima=[],nonzero=[];
function dot(a,b){let z=0n;for(let k=0;k<dim;k++)if(a[k]&&b[k])z+=BigInt(a[k])*BigInt(b[k]);return z}
function stats(a){let max=0,n=0;for(let x of a){ck(Number.isSafeInteger(x),'safe vector');if(x){n++;max=Math.max(max,Math.abs(x))}}return{max,n}}
function Hmul(a,b){let z=stats(a);ck(z.max*180<2**53,'safe multiplication and accumulation');b.fill(0);for(let k=0;k<dim;k++)if(a[k]){let x=a[k];action(k,(l,w)=>b[l]+=x*w)}return stats(b)}
let s0=stats(A),s1=stats(C);maxima.push(s0.max,s1.max);nonzero.push(s0.n,s1.n);
moments.push(dot(A,A),dot(A,C),dot(C,C));
let s2=Hmul(C,A);maxima.push(s2.max);nonzero.push(s2.n);moments.push(dot(C,A),dot(A,A));
let s3=Hmul(A,C);maxima.push(s3.max);nonzero.push(s3.n);moments.push(dot(A,C),dot(C,C));
let s4=Hmul(C,A);maxima.push(s4.max);nonzero.push(s4.n);moments.push(dot(C,A));
return {dim,initialTouched:touchedN,moments:moments.map(String),maxima,nonzero}
}function polynomialAudit(seed,rounded,author,r){const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);ck(same(seed.map(x=>Math.floor((x+500000)/1000000)),rounded)&&same(r.moments,author.moments)&&same(r.nonzero.slice(0,4),author.dims)&&r.dim===author.N,'source/recurrence');
let mu=r.moments.map(BigInt),T=10n**12n,fl=(n,d)=>n/d-(n<0n&&n%d?1n:0n),ce=(n,d)=>-fl(-n,d);
function poly(roots){let p=[1n];for(let x of roots){let q=Array(p.length+1).fill(0n);for(let i=0;i<p.length;i++){q[i]-=BigInt(x)*p[i];q[i+1]+=p[i]}p=q}return p}
function ray(p){let n=0n,e=0n;for(let i=0;i<p.length;i++)for(let j=0;j<p.length;j++){n+=p[i]*p[j]*mu[i+j];e+=p[i]*p[j]*mu[i+j+1]}ck(n>0n,'norm');return{n,e,d:5n*n}}
let rows=[];for(let a of author.rays){let p=poly(a.roots),v=ray(p);ck(same(p.map(String),a.p)&&String(v.n)===a.n&&String(v.e)===a.e,'ray');rows.push({roots:a.roots,p:p.map(String),norm:a.n,e5:a.e,U12:[String(fl(v.e*T,v.d)),String(ce(v.e*T,v.d))]})}
let v1=ray(poly(author.rays[0].roots)),v3=ray(poly(author.rays[2].roots)),gainN=v1.e*v3.d-v3.e*v1.d,gainD=v1.d*v3.d,marginN=-52089063n*v3.d-v3.e*5000000n,marginD=5000000n*v3.d,nextN=-57883368n*v3.d-v3.e*5000000n;
let scan=[];for(let degree=1;degree<=3;degree++){let best=null,count=0;function rec(a,r){if(r.length===degree){let x=ray(poly(r));count++;if(!best||x.e*best.n<best.e*x.n)best={...x,roots:r};return}for(let i=a;i<=0;i++)rec(i,[...r,i])}rec(-70,[]);ck(same(best.roots,author.rays[degree-1].roots),'bounded root scan');scan.push({degree,count,roots:best.roots,n:String(best.n),e:String(best.e)})}
return{rows,trueGain12:[String(fl(gainN*T,gainD)),String(ce(gainN*T,gainD))],Sge6Margin12:[String(fl(marginN*T,marginD)),String(ce(marginN*T,marginD))],Sge5Nonwin12:[String(fl(nextN*T,marginD)),String(ce(nextN*T,marginD))],nominalCenterGap12:[String(fl((v3.e*100000n+1186272n*v3.d)*T,v3.d*100000n)),String(ce((v3.e*100000n+1186272n*v3.d)*T,v3.d*100000n))],scan}}
if(typeof require!=='undefined'){let fs=require('fs'),read=x=>JSON.parse(fs.readFileSync(x,'utf8')),seed=read(process.argv[2]),rounded=read(process.argv[3]),a=read(process.argv[4]),r=seam(seed);console.log(JSON.stringify({recurrence:r,polynomials:polynomialAudit(seed,rounded,a,r)},null,2))}
