function hub(r,s){
const F=10n**30n,T=10n**12n,pop=x=>{let n=0;for(;x;x&=x-1)n++;return n},words=Array.from({length:256},(_,x)=>x).filter(x=>pop(x&15)===2&&pop(x>>4)===2),idx=new Map(words.map((x,i)=>[x,i])),D=words.map(x=>pop((x&15)&(x>>4))),P=D.map((d,i)=>d===0?i:-1).filter(i=>i>=0),Q=D.map((d,i)=>d>0?i:-1).filter(i=>i>=0),K=words.map(()=>words.map(()=>0n)),q=r.v.map(BigInt),links=[0,0,0];
for(let [i,x]of words.entries())for(let spin=0;spin<2;spin++)for(let u=0;u<3;u++){let a=4*spin+u,b=a+1;if(((x>>a)^(x>>b))&1){let j=idx.get(x^(1<<a)^(1<<b));K[i][j]=-1n;links[!D[i]&&!D[j]?0:D[i]&&D[j]?2:1]++}}
let dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0n),h=K.map((row,i)=>dot(row,q)+4n*BigInt(D[i])*q[i]),N=dot(q,q),H=dot(q,h),HH=dot(h,h),p=dot(q,q.map((x,i)=>D[i]===0?x:0n)),kin=dot(q,K.map(row=>dot(row,q))),parts=[0n,0n,0n];for(let i=0;i<36;i++)for(let j=0;j<36;j++)parts[!D[i]&&!D[j]?0:D[i]&&D[j]?2:1]+=q[i]*K[i][j]*q[j];
if(N!==BigInt(r.N)||H!==BigInt(r.H)||HH!==BigInt(r.K)||parts[0]!==0n||parts.reduce((a,b)=>a+b)!==kin)throw Error("moments");
const fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),sqrt=n=>{if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}},ru=(a,b)=>{let x=sqrt(a/b);return x*x*b===a?x:x+1n};
let BB=P.map(i=>P.map(j=>Q.reduce((v,k)=>v+K[i][k]*K[j][k],0n)));
function pd(e){let A=BB.map((row,i)=>row.map((x,j)=>(i===j?e:0n)-x*F)),old=1n,p=[];for(let i=0;i<A.length;i++){let d=A[i][i];p.push(d);if(d<=0n)return {pass:false,p};for(let j=i+1;j<A.length;j++)for(let k=i+1;k<A.length;k++){let v=A[j][k]*d-A[j][i]*A[i][k];if(v%old)throw Error("Bareiss");A[j][k]=v/old}old=d}return {pass:true,p}}
let lo=0n,hi=20n*F;while(hi-lo>1n){let m=(lo+hi)/2n;if(pd(m).pass)hi=m;else lo=m}let cap=ru(hi*F,1n),Kcap=ru(20n*F*F,1n);
let V=N*HH-H*H,L1=BigInt(s.levels[1].L),dist=L1*N-H*T,delta=ru(V*T*T*F*F,dist*dist);if(dist<=0n||V<0n)throw Error("pole");
let energy=[fl((H*dist-V*T)*F,N*dist),ce(H*F,N)],oldE=[BigInt(s.levels[0].L)*F/T,BigInt(s.levels[0].U)*F/T],it=(a,norm)=>[fl(a*F,N)-ce(2n*norm*delta,F),ce(a*F,N)+ce(2n*norm*delta,F)],direct=it(parts[1],cap),kinI=it(kin,Kcap),d2=ce(delta*delta,F),f=F-d2,pr=[fl(p*F,N),ce(p*F,N)],sl=sqrt(pr[0]*f)-ru((F-pr[0])*d2,1n),su=ru(pr[1]*f,1n)+ru((F-pr[1])*d2,1n);if(d2>pr[0]||d2>F-pr[1])throw Error("angle guard");let prob=[fl(sl*sl,F),ce(su*su,F)];
let id=e=>[fl(2n*e[0]*prob[1],F),ce(2n*e[1]*prob[0],F)],oldid=id(oldE),tid=id(energy),inter=[direct[0]>tid[0]?direct[0]:tid[0],direct[1]<tid[1]?direct[1]:tid[1]],width=direct[1]-direct[0],gain=fl((width-(inter[1]-inter[0]))*1000000n,width),ratio=[fl(-inter[1]*F,-kinI[0]),ce(-inter[0]*F,-kinI[1])];
// Exact free same-geometry spin Slater orbital pairs in Q(phi), phi²=phi+1.
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>a.map(x=>-x),mul=(a,b)=>[a[0]*b[0]+a[1]*b[1],a[0]*b[1]+a[1]*b[0]+a[1]*b[1]],sc=(a,b)=>a.map(x=>x*b),Z=[0n,0n],one=[1n,0n],phi=[0n,1n],v1=[one,phi,phi,one],v2=[phi,one,neg(one),neg(phi)];
function pair(x){let [i,j]=[0,1,2,3].filter(i=>x>>i&1);return add(mul(v1[i],v2[j]),neg(mul(v1[j],v2[i])))}
let fq=words.map(x=>mul(pair(x&15),pair(x>>4))),fN=Z,fp=Z,fkin=Z,fcross=Z;
for(let i=0;i<36;i++){let w=mul(fq[i],fq[i]);fN=add(fN,w);if(!D[i])fp=add(fp,w);let h=K[i].reduce((z,v,j)=>add(z,sc(fq[j],v)),Z),expected=mul([2n,-4n],fq[i]);if(h.some((x,j)=>x!==expected[j]))throw Error("free eigen");for(let j=0;j<36;j++){let z=sc(mul(fq[i],fq[j]),K[i][j]);fkin=add(fkin,z);if(Boolean(D[i])!==Boolean(D[j]))fcross=add(fcross,z)}}
if(fcross.some((x,j)=>x!==sc(mul([2n,-4n],fp),2n)[j]))throw Error("identity free");
let ph=[fl(F+sqrt(5n*F*F),2n),ce(F+ru(5n*F*F,1n),2n)],alg=(a)=>[a[0]*F+a[1]*(a[1]>=0n?ph[0]:ph[1]),a[0]*F+a[1]*(a[1]>=0n?ph[1]:ph[0])],pn=alg(fp),nn=alg(fN),fr=[fl(2n*pn[0]*F,nn[1]),ce(2n*pn[1]*F,nn[0])];
return JSON.parse(JSON.stringify({N,H,HH,V,dist,delta,p,kin,parts,links,P:P.length,Q:Q.length,BB,BBfloor:lo,BBceil:hi,pivots:pd(hi).p,cap,Kcap,energy,oldE,prob,direct,oldid,tid,inter,gain,ratio,free:{fN,fp,fkin,fcross,fr},contrast:ratio[0]-fr[1]},(_,v)=>typeof v==="bigint"?String(v):v))}

const fs=require("fs");console.log(JSON.stringify(hub(...process.argv.slice(2).map(x=>JSON.parse(fs.readFileSync(x,"utf8")))),null,2));
