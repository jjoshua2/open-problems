function calc(row,cert){
const F=10n**15n,T=10n**12n,pop=x=>{let k=0;for(;x;x&=x-1)k++;return k},words=Array.from({length:65536},(_,i)=>i).filter(x=>pop(x)===5),idx=new Map(words.map((x,i)=>[x,i])),bonds=[];
for(let i=0;i<16;i++){let x=i%4,y=i>>2;bonds.push([i,(x+1)%4+4*y],[i,x+4*((y+1)%4)])}
let W=words.map(x=>bonds.reduce((s,[a,b])=>s+(x>>a&1)*(x>>b&1),0)),q=row.q0.map(a=>a.map(BigInt)),N=0n,p0=0n,H=0n,HH=0n,Kin=0n,parts=[0n,0n,0n],links=[0,0,0],mdeg=Array(3).fill(0),Wmean=0n;
for(let i=0;i<words.length;i++){let x=words[i],a=q[i],d=a[0]**2n+a[1]**2n;N+=d;Wmean+=BigInt(W[i])*d;if(!W[i])p0+=d;let k=[0n,0n],degree=[0,0,0];for(let [u,v]of bonds)if((x>>u^x>>v)&1){let j=idx.get(x^(1<<u)^(1<<v)),lo=Math.min(u,v),hi=Math.max(u,v),sg=pop(x&((1<<hi)-(1<<(lo+1))))%2?1n:-1n,c=!W[i]&&!W[j]?0:W[i]&&W[j]?2:1;let b=q[j];k[0]+=sg*b[0];k[1]+=sg*b[1];parts[c]+=sg*(a[0]*b[0]+a[1]*b[1]);links[c]++;degree[c]++}
for(let c=0;c<3;c++)mdeg[c]=Math.max(mdeg[c],degree[c]);Kin+=a[0]*k[0]+a[1]*k[1];let V=row.v===10?1600n:16n,h=k.map((z,j)=>160n*z+V*BigInt(W[i])*a[j]);H+=a[0]*h[0]+a[1]*h[1];HH+=h[0]**2n+h[1]**2n;}
if(N!==BigInt(row.NN[0])||H!==BigInt(row.HH[0])||HH!==BigInt(row.KK[0])||Kin!==parts.reduce((a,b)=>a+b,0n))throw Error("moments");
let fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),sqrt=n=>{if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}},rootup=(a,b)=>{let x=sqrt(a/b);return x*x*b===a?x:x+1n},[L0,U0,L1]=cert.bounds.map(BigInt),V= N*HH-H*H,dist=L1*160n*N-H*T,delta=rootup(V*T*T*F*F,dist*dist);
if(dist<=0n||V<0n)throw Error("pole");let cap=mdeg.map(x=>BigInt(Math.min(12,x))),it=(v,norm)=>[fl(v*F,N)-2n*norm*delta,ce(v*F,N)+2n*norm*delta],K=it(Kin,12n),Q=parts.map((x,i)=>it(x,cap[i])),prob=[fl(p0*F,N)-delta,ce(p0*F,N)+delta];
// sharp projector angle enclosure, via squared root product bound, p exact and F_ground≥1-δ²
let d2=ce(delta*delta,F),f=F-d2,sp=[fl(p0*F,N),ce(p0*F,N)],rlo=(a,b)=>sqrt(a*b),rhi=(a,b)=>rootup(a*b,1n),lo=rlo(sp[0],f)-rhi(F-sp[0],d2),hi=rhi(sp[1],f)+rhi(F-sp[1],d2);if(d2>sp[0]||d2>F-sp[1])throw Error('projector angle guard');let angle=[lo>0n?fl(lo*lo,F):0n,hi>F?F:ce(hi*hi,F)];if(angle[0]>prob[0])prob[0]=angle[0];if(angle[1]<prob[1])prob[1]=angle[1];
let EP=[fl(L0*prob[1],T),ce(U0*prob[0],T)],identity=[2n*(EP[0]-Q[0][1]),2n*(EP[1]-Q[0][0])],cross=Q[1],inter=[cross[0]>identity[0]?cross[0]:identity[0],cross[1]<identity[1]?cross[1]:identity[1]];
if(K[1]>=0n||inter[1]>=0n)throw Error("negative kinetic");let ratio=[fl(-inter[1]*F,-K[0]),ce(-inter[0]*F,-K[1])],standard=[fl(-cross[1]*F,-K[0]),ce(-cross[0]*F,-K[1])],width=cross[1]-cross[0],gain=fl((width-(inter[1]-inter[0]))*1000000n,width);
return JSON.parse(JSON.stringify({v:row.v,N,H,HH,V,dist,delta,p0,Kin,Wmean,parts,links,mdeg,cap,K,Q,prob,angle,identity,cross,inter,ratio,standard,gain},(_,v)=>typeof v==="bigint"?String(v):v))}

const fs=require("fs"),r=process.argv.slice(2).map(x=>JSON.parse(fs.readFileSync(x,"utf8"))),cert=r.pop().out;console.log(JSON.stringify(r.map(x=>calc(x,cert.find(z=>z.v===x.v))),null,2));
