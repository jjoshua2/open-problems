
function chainIndependent(src,expected){
 const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,R=(a,b=1n)=>{if(b<0n){a=-a;b=-b}if(!b)throw Error("zero");let g=gcd(a,b);return[a/g,b/g]},dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n),primitive=a=>{let g=a.reduce((x,y)=>gcd(x,y),0n);if(!g)throw Error("rank");return a.map(x=>x/g)},floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b);
 const str=r=>r.join('/');
 function dyadic(x){let a=new ArrayBuffer(8),v=new DataView(a);v.setFloat64(0,x,true);let low=BigInt(v.getUint32(0,true)),high=v.getUint32(4,true),exp=(high>>>20)&2047;if(exp===2047)throw Error("nonfinite");let m=BigInt(high&0xfffff)*4294967296n+low;if(exp)m+=2n**52n;let pow=(exp||1)-1075;if(high>>>31)m=-m;return pow<0?R(m,2n**BigInt(-pow)):R(m*2n**BigInt(pow))}
 if(src.actual.U!==2||JSON.stringify(src.sector)!=="[5,5]"||JSON.stringify(src.actual.spins.up)!==JSON.stringify(src.actual.spins.dn))throw Error("actual");
 let d=src.actual.spins.up;if(d[1].length!==9||d[1].some(x=>x[2]!==0))throw Error("bath");let D=2n**100n,den=x=>{let r=dyadic(x);if(D%r[1])throw Error("den");return r[0]*(D/r[1])},H=Array.from({length:10},()=>Array(10).fill(0n));H[0][0]=den(d[0]);for(let i=1;i<10;i++){H[i][i]=den(d[1][i-1][0]);H[i][0]=H[0][i]=den(d[1][i-1][1]);}
 let mv=x=>H.map(r=>dot(r,x)),e0=[1n,...Array(9).fill(0n)],pow=e0,vec=[];
 // Independent full Gram-Schmidt of integer powers, reduce each vector to primitive gcd, orient to positive neighbor.
 for(let j=0;j<10;j++){let v=pow.slice();for(let u of vec){let z=dot(u,u),w=dot(u,v);v=primitive(v.map((x,i)=>z*x-w*u[i]));}if(j&&dot(vec[j-1],mv(v))<0n)v=v.map(x=>-x);if(j&&v[0]!==0n)throw Error("bath not orthogonal");if(vec.some(u=>dot(u,v)!==0n))throw Error("orthogonal");vec.push(v);if(j<9)pow=primitive(mv(pow));}
 let norms=vec.map(x=>dot(x,x));if(norms.some(x=>x<=0n))throw Error("norm");let alpha=[],beta=[];
 for(let i=0;i<10;i++)for(let j=0;j<=i;j++){let v=dot(vec[i],mv(vec[j]));if(i===j)alpha.push(R(v,D*norms[i]));else if(i===j+1){if(v<=0n)throw Error("beta");beta.push(R(v*v,D*D*norms[i]*norms[j]));}else if(v!==0n)throw Error("not tridiagonal");}
 let S=10n**16n,isqrt=x=>{if(x<0n)throw Error("sqrt");if(x===0n)return 0n;let a=1n<<BigInt(Math.ceil(x.toString(2).length/2));while(true){let b=(a+x/a)/2n;if(b>=a)return a;a=b}},alo=alpha.map(([a,b])=>floor(a*S,b)),blo=beta.map(([a,b])=>{let z=isqrt(a*S*S/b);if(z*z*b>a*S*S||(z+1n)**2n*b<=a*S*S)throw Error("sqrt bounds");return z});
 let chain={al:alpha.map(str),be:beta.map(str),alo:alo.map(String),blo:blo.map(String),scale:String(S)};if(JSON.stringify(chain)!==JSON.stringify(expected.chain))throw Error("chain mismatch");

 return chain;
}
function auditScalar(src,expected){
 const S=10n**12n,B=2n**100n,fl=(x,y)=>x>=0n?x/y:-((-x+y-1n)/y);
 function exact(x){let a=new ArrayBuffer(8),d=new DataView(a);d.setFloat64(0,x);let t=d.getBigUint64(0),e=Number(t>>52n&2047n),m=(t&((1n<<52n)-1n))+(e?1n<<52n:0n),p=(e||1)-1075+100;if(!m)return 0n;if(p<0)throw Error("dyadic range");return (t>>63n?-m:m)<<BigInt(p)}
 let h=src.actual.spins.up,ed=exact(h[0]),e=h[1].map(z=>exact(z[0])),v=h[1].map(z=>exact(z[1])),rd=fl(ed*S,B),re=e.map(x=>fl(x*S,B)),rv=v.map(x=>fl(x*S,B));
 if(String(rd)!==expected.ed||JSON.stringify(re.map(String))!==JSON.stringify(expected.e)||JSON.stringify(rv.map(String))!==JSON.stringify(expected.v))throw Error("rounding");
 function inertia(d,e,v,x,a){let p=e.map(z=>z-x);if(p.some(z=>!z))return null;let prod=p.reduce((z,t)=>z*t,1n),Q=(d+a-x)*prod;for(let i=0;i<p.length;i++)Q-=v[i]*v[i]*(prod/p[i]);if(!Q)return null;return p.filter(z=>z<0n).length+Number(Q*prod<0n)}
 let floor=[],actualChecks=0,roundedChecks=0;
 for(let j=0;j<=100;j++){let a=BigInt(j)*S/50n,x=expected.floor[j];if(String(a)!==x.a)throw Error("grid");let ev=[];
 for(let k=0;k<10;k++){let lo=-6n*S,hi=6n*S;if(inertia(rd,re,rv,lo,a)!==0||inertia(rd,re,rv,hi,a)!==10)throw Error("endpoints");
 while(hi-lo>4n){let t=(hi+lo)/2n,c=inertia(rd,re,rv,t,a);if(c===null){t++;c=inertia(rd,re,rv,t,a);if(c===null){t-=2n;c=inertia(rd,re,rv,t,a);if(c===null)break}}if(c<=k)lo=t;else hi=t}
 let l=lo-10n;if(String(l)!==x.ev[k])throw Error("stored floor");if(inertia(rd,re,rv,lo,a)>k)throw Error("rounded lower");roundedChecks++;
 // Exact actual matrix direct integer representation on common denominator B*S.
 let c=inertia(ed*S,e.map(y=>y*S),v.map(y=>y*S),l*B,a*B);if(c===null||c>k)throw Error("actual floor");actualChecks++;ev.push(l)}
 let sp=[0n];for(let i of ev)sp.push(sp.at(-1)+i);if(JSON.stringify(sp.map(String))!==JSON.stringify(x.sp))throw Error("prefix");floor.push({a,sp})}
 let rows=[];for(let u=0;u<=10;u++)for(let v=u;v<=10;v++){let best;for(let {a,sp}of floor){let L=sp[u]+sp[v]-a;if(!best||L>best.L)best={u,v,L,a}}rows.push({...best,L:String(best.L),a:String(best.a)})}
 if(JSON.stringify(rows)!==JSON.stringify(expected.rows))throw Error("sector max");return{rows,actualChecks,roundedChecks}}
function auditMixed(chain,raw,u,v,expected){
 let S=BigInt(chain.scale),T=10n**12n,alo=chain.alo.map(BigInt),blo=chain.blo.map(BigInt),floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),parity=x=>{let p=0;while(x){x&=x-1;p^=1}return p},gauge=x=>parity(x&0b10101010101010101010)?-1:1;
 function masks(n){let r=[];function C(j,k,m){if(k===0){r.push(m);return}for(let i=j;i<=10-k;i++)C(i+1,k-1,m|1<<i)}C(0,n,0);return r.sort((a,b)=>a-b)}
 let U=masks(u),V=masks(v),M=U.length,N=V.length,ix=new Map(U.map((m,i)=>[m,i])),jx=new Map(V.map((m,i)=>[m,i])),q=raw.map(BigInt);if(q.length!==M*N||q.some(x=>x<=0n))throw Error("q");let links=0,norm=0n,Hhi=0n,min=null;
 function car(m,i,create){if(Boolean(m&(1<<i))===create)return null;return [m^(1<<i),parity(m&((1<<i)-1))?-1:1]}
 function diag(m){let x=0n;for(let i=0;i<20;i++)if(m&(1<<i))x+=alo[i%10];if((m&1)&&(m&1024))x+=2n*S;return x}
 for(let i=0;i<M;i++)for(let j=0;j<N;j++){let m=U[i]|V[j]<<10,p=i*N+j,x=q[p],d=diag(m),lo=d*x,hi=(d+BigInt(u+v))*x;for(let s=0;s<2;s++)for(let b=0;b<9;b++)for(let rev=0;rev<2;rev++){let a=s*10+b+rev,t=s*10+b+1-rev,z=car(m,a,false);if(!z)continue;let y=car(z[0],t,true);if(!y)continue;if(z[1]*y[1]!==1||gauge(m)*gauge(y[0])!==-1)throw Error("CAR");let back=car(y[0],t,false),end=car(back[0],a,true);if(end[0]!==m||back[1]*end[1]!==1)throw Error("reverse");let k=ix.get(y[0]&1023),l=jx.get(y[0]>>10);if(k===undefined||l===undefined)throw Error("rank");let w=q[k*N+l];lo-=(blo[b]+1n)*w;hi-=blo[b]*w;links++}
 if(!min||lo*min[1]<min[0]*x)min=[lo,x];norm+=x*x;Hhi+=x*hi}
 let out={u,v,D:M*N,links,L12:String(floor(min[0]*T,min[1]*S)),U12:String(-floor(-Hhi*T,norm*S)),min:[String(min[0]),String(min[1]*S)],N:String(norm),Hhi:String(Hhi)};
 if(JSON.stringify(out)!==JSON.stringify(expected))throw Error("mixed mismatch "+JSON.stringify(out));return out}
function complete(chain,scalar,mixed,expected){let abs=x=>x>=0n?x:-x,err=chain.alo.slice(1).map(BigInt).reduce((s,x)=>s+2n*(abs(x)>abs(x+1n)?abs(x):abs(x+1n)),0n),err12=(err+9999n)/10000n,U=-10487128484702n;let rows=scalar.rows.map(x=>{let L=BigInt(x.L),method="scalar shift";if(x.u===4&&x.v===5){L=BigInt(mixed[0].L12);method="positive q"}if(x.u===4&&x.v===6){L=BigInt(mixed[1].L12);method="positive q"}if(x.u===5&&x.v===6){L=BigInt(mixed[0].L12)-err12;method="q+PH norm"}return {...x,selected:String(L),method,gap:String(L-U)}});if(JSON.stringify({err:String(err),err12:String(err12),rows})!==JSON.stringify(expected))throw Error("final");
 let all=[];for(let u=0;u<11;u++)for(let v=0;v<11;v++)if(u!==5||v!==5){let z=rows.find(x=>x.u===Math.min(u,v)&&x.v===Math.max(u,v));all.push({...z,u,v})}let min=r=>r.reduce((a,b)=>BigInt(a.gap)<BigInt(b.gap)?a:b);let scalarFails=all.filter(x=>BigInt(x.L)<=U),g=min(all),odd=min(all.filter(x=>[9,11].includes(x.u+x.v))),spin=min(all.filter(x=>x.u+x.v===10));if(all.length!==120||scalarFails.length!==6||BigInt(g.gap)<=10000000000n)throw Error("coverage");return{err:String(err),err12:String(err12),ordered:all,scalarFailures:scalarFails.map(x=>[x.u,x.v]),gap:g,odd,spin}}
const fs=require('fs'),read=p=>JSON.parse(fs.readFileSync(p,'utf8')),path=require('path'),dir=process.argv[2],prior=read(process.argv[3]),src=read(path.join(dir,'source.json')),expected=read(path.join(dir,'rows.json')),chain=chainIndependent(src,prior),scalar=auditScalar(src,expected.scalar),mixed=[];for(let [u,v,n] of [[4,5,9],[4,6,8]]){let q=Array.from({length:n},(_,i)=>read(path.join(dir,'q'+u+v+'_'+String(i).padStart(2,'0')+'.json'))).flat();mixed.push(auditMixed(chain,q,u,v,expected.mixed[mixed.length]))}console.log(JSON.stringify({scalar,mixed,final:complete(chain,scalar,mixed,expected.final)},null,2));
