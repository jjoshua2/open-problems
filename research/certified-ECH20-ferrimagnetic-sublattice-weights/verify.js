function makeGraph(L){
 const N=5*L*L,site=(x,y,a)=>5*((((x%L)+L)%L)*L+((y%L)+L)%L)+a,edges=[],hub=[],edgeSites=[];
 for(let x=0;x<L;x++)for(let y=0;y<L;y++){hub.push(site(x,y,0),site(x,y,1));for(let e=0;e<3;e++){let dx=e===1?-1:0,dy=e===2?-1:0,E=site(x,y,e+2),A=site(x,y,0),B=site(x+dx,y+dy,1);edges.push([A,E],[B,E]);edgeSites.push({E,A,B})}}
 let A=hub.filter(x=>x%5===0),B=hub.filter(x=>x%5===1),adj=Array.from({length:N},()=>[]);for(let[u,v]of edges){adj[u].push(v);adj[v].push(u)}let seen=new Set([0]),q=[0];for(let i=0;i<q.length;i++)for(let j of adj[q[i]])if(!seen.has(j)){seen.add(j);q.push(j)}
 if(seen.size!==N||new Set(edges.map(a=>a.slice().sort((a,b)=>a-b).join(","))).size!==6*L*L||hub.some(i=>adj[i].length!==3)||edgeSites.some(e=>adj[e.E].length!==2)||A.length!==L*L||B.length!==L*L)throw Error("graph");
 return{L,N,edges,A,B,edgeSites,adj};
}
function automorphisms(g){
 if(g.L!==2)throw Error("cube L");let as=g.A,bs=g.B,non=as.map(a=>bs.find(b=>!g.edgeSites.some(e=>e.A===a&&e.B===b)));if(new Set(non).size!==4)throw Error("missing");
 function make(p,flip){let perm=Array(g.N).fill(-1);for(let i=0;i<4;i++){perm[as[i]]=flip?non[p[i]]:as[p[i]];perm[non[i]]=flip?as[p[i]]:non[p[i]]}for(let e of g.edgeSites){let a=perm[e.A],b=perm[e.B];let v=g.edgeSites.find(x=>x.A===a&&x.B===b||x.A===b&&x.B===a);if(!v)throw Error("edge map");perm[e.E]=v.E}if(new Set(perm).size!==g.N||perm.some(x=>x<0))throw Error("permutation");return perm}
 let gens=[make([1,0,2,3],false),make([0,2,1,3],false),make([0,1,3,2],false),make([0,1,2,3],true)];
 let key=(a,b)=>Math.min(a,b)+","+Math.max(a,b),es=new Set(g.edges.map(e=>key(...e)));for(let p of gens)for(let e of g.edges)if(!es.has(key(p[e[0]],p[e[1]])))throw Error("automorphism");return gens;
}
function calc(g,k,step=1600){
 const N=g.N,gens=automorphisms(g),pop=x=>{let z=0;while(x){z++;x&=x-1}return z},ts=gens.map(p=>Array.from({length:3},(_,j)=>Uint32Array.from({length:256},(_,x)=>{let z=0;for(let i=0;i<8&&8*j+i<N;i++)if(x>>i&1)z|=1<<p[8*j+i];return z}))),perm=(m,t)=>t[0][m&255]|t[1][m>>8&255]|t[2][m>>16&255],orb=new Int32Array(1<<N).fill(-1),rep=[],mult=[];
 let full=0;for(let m=0;m<1<<N;m++)if(pop(m)===k){full++;if(orb[m]>=0)continue;let i=rep.length,q=[m];orb[m]=i;for(let j=0;j<q.length;j++)for(let t of ts){let x=perm(q[j],t);if(orb[x]<0){orb[x]=i;q.push(x)}else if(orb[x]!==i)throw Error("orbit")};rep.push(m);mult.push(q.length)}
 let rows=[],M=rep.length;for(let m of rep){let mix=0,off=new Map();for(let [u,v]of g.edges)if(((m>>u)^(m>>v))&1){mix++;let o=orb[m^(1<<u)^(1<<v)];if(o<0)throw Error("neighbor");off.set(o,(off.get(o)||0)+2)}rows.push({diag:g.edges.length-2*mix,off:[...off]})}
 let v=new Float64Array(M).fill(1),out=new Float64Array(M),E=0;
 for(let it=0;it<step;it++){let max=0;for(let i=0;i<M;i++){let r=rows[i],z=(g.edges.length-r.diag)*v[i];for(let [j,w] of r.off)z+=w*v[j];out[i]=z;max=Math.max(max,z)}if(max===0)break;for(let i=0;i<M;i++)out[i]/=max;[v,out]=[out,v]}
 let q=Array.from(v,x=>Math.max(1,Math.round(x*1e14)));return {k,full,rep,mult,rows,q,min:Math.min(...q),max:Math.max(...q),gens};
}
function certify(g,w){
 const N=g.N,pop=x=>{let z=0;while(x){z++;x&=x-1}return z},orb=new Int32Array(1<<N).fill(-1);function perm(m,p){let z=0;for(let i=0;i<N;i++)if(m>>i&1)z|=1<<p[i];return z}
 let rep=w.rep,mul=w.mult,q=w.q.map(BigInt);if(rep.length!==mul.length||rep.length!==q.length||q.some(x=>x<=0n))throw Error("witness");
 for(let i=0;i<rep.length;i++){let m=rep[i];if(orb[m]>=0||pop(m)!==w.k)throw Error("rep");let Q=[m];orb[m]=i;for(let j=0;j<Q.length;j++)for(let p of w.gens){let x=perm(Q[j],p);if(orb[x]<0){orb[x]=i;Q.push(x)}else if(orb[x]!==i)throw Error("orbit")};if(Q.length!==mul[i]||Math.min(...Q)!==m)throw Error("orbit counts")}
 let norm=0n,energy=0n,lo=null,hi=null,loMask=null,hiMask=null,full=0;
 for(let m=0;m<1<<N;m++)if(pop(m)===w.k){full++;let i=orb[m];if(i<0)throw Error("missing row");let x=q[i],h=BigInt(g.edges.length)*x;for(let[u,v]of g.edges)if(((m>>u)^(m>>v))&1){let j=orb[m^(1<<u)^(1<<v)];if(j<0)throw Error("neighbor");h-=2n*(x+q[j])}norm+=x*x;energy+=x*h;if(lo===null||h*lo[1]<lo[0]*x){lo=[h,x];loMask=m}if(hi===null||h*hi[1]>hi[0]*x){hi=[h,x];hiMask=m}}
 if(full!==w.full)throw Error("full rows");let f=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),c=(a,b)=>-f(-a,b),scale=10n**12n;
 return {k:w.k,Mz:N/2-w.k,orbits:rep.length,full,lo:lo.map(String),hi:hi.map(String),loMask,hiMask,norm:String(norm),energy:String(energy),rawLower:String(f(lo[0]*scale,lo[1])),rawUpper:String(c(energy*scale,norm)),rawRowUpper:String(c(hi[0]*scale,hi[1])),siteLower:String(f(lo[0]*scale,lo[1]*BigInt(4*N))),siteUpper:String(c(energy*scale,norm*BigInt(4*N))),scale:String(scale)};
}

function transfer(w){
let g=makeGraph(2),N=20,hub=new Set([...g.A,...g.B]),pc=new Uint8Array(1<<N),q8=new Float64Array(1<<N),q9=new Float64Array(1<<N),q10=new Float64Array(1<<N),u9=new Float64Array(1<<N),u10=new Float64Array(1<<N),masks=[],idx=new Int32Array(1<<N).fill(-1);for(let x=1;x<1<<N;x++)pc[x]=pc[x&(x-1)]+1;
function perm(x,p){let y=0;for(let i=0;i<N;i++)if(x>>i&1)y|=1<<p[i];return y}
for(let i=0;i<w.rep.length;i++){let x=w.rep[i],todo=[x];if(q8[x])throw Error("duplicate");q8[x]=w.q[i];for(let j=0;j<todo.length;j++)for(let p of w.gens){let y=perm(todo[j],p);if(!q8[y]){q8[y]=w.q[i];todo.push(y)}else if(q8[y]!==w.q[i])throw Error("q conflict")}if(todo.length!==w.mult[i])throw Error("orbit")}
let s9=0,s10=0,negative9=0,negative10=0;for(let x=0;x<1<<N;x++)if(pc[x]===9){for(let b=0;b<N;b++)if(x>>b&1){let a=q8[x^(1<<b)];q9[x]+=(hub.has(b)?-1:1)*a;u9[x]+=a}if(q9[x]<=0)negative9++;s9++}
for(let x=0;x<1<<N;x++)if(pc[x]===10){idx[x]=masks.length;masks.push(x);for(let b=0;b<N;b++)if(x>>b&1){let y=x^(1<<b);q10[x]+=(hub.has(b)?-1:1)*q9[y];u10[x]+=u9[y]}if(q10[x]<=0)negative10++;s10++}
let orb=new Int32Array(1<<N).fill(-1),rep=[],mult=[];for(let x of masks){if(orb[x]>=0)continue;let i=rep.length,queue=[x];orb[x]=i;for(let j=0;j<queue.length;j++)for(let p of w.gens){let y=perm(queue[j],p);if(orb[y]<0){orb[y]=i;queue.push(y)}else if(orb[y]!==i)throw Error("orbit collision")};rep.push(x);mult.push(queue.length);for(let y of queue)if(q10[x]!==q10[y]||u10[x]!==u10[y])throw Error("transfer orbit")}
let rows=rep.map(x=>{let di=g.edges.length,near=[];for(let [a,b]of g.edges)if(((x>>a)^(x>>b))&1){di-=2;near.push(orb[x^(1<<a)^(1<<b)])}return {di,near}});
function norm(v){let max=0;for(let x of v)max=Math.max(max,x);if(max<=0)throw Error("nonpositive");return v.map(x=>Math.max(1,Math.round(x/max*1e14)))}
let signed=norm(rep.map(x=>q10[x])),unsigned=norm(rep.map(x=>u10[x])),cold=Array(rep.length).fill(1e14);
function refine(v,steps){let a=Float64Array.from(v),z=new Float64Array(a.length);for(let j=0;j<steps;j++){let max=0;for(let i=0;i<a.length;i++){let t=(24-rows[i].di)*a[i];for(let k of rows[i].near)t+=2*a[k];z[i]=t;max=Math.max(max,t)}for(let i=0;i<a.length;i++)a[i]=z[i]/max}return norm(Array.from(a))}
function exact(v){let Q=v.map(BigInt),minN=null,minD=1n,num=0n,den=0n,bad=0;for(let i=0;i<rows.length;i++){let x=Q[i],y=BigInt(rows[i].di)*x;for(let j of rows[i].near)y-=2n*Q[j];if(minN===null||y*minD<minN*x){minN=y;minD=x}let w=BigInt(mult[i]);num+=w*x*y;den+=w*x*x;if(1000000n*y< -37324614n*x)bad+=mult[i]}return{minN:String(minN),minD:String(minD),num:String(num),den:String(den),floor:Number(minN)/Number(minD),rayleigh:Number(num)/Number(den),bad}}
let trials=[signed,unsigned,cold].map((v,i)=>({before:exact(v),q:refine(v,100)}));for(let t of trials)t.after=exact(t.q);
return {g,masks,idx,orb,rep,mult,rows,trials,s9,s10,negative9,negative10}}

function gap(s,R=8){let n=s.masks.length,Q=s.trials[0].q.map(BigInt),q=s.masks.map(x=>Q[s.orb[x]]),qs=s.masks.map(x=>Number(Q[s.orb[x]])),bonds=s.g.edges.map(([a,b])=>(1<<a)|(1<<b)),roots=Array.from({length:n},(_,i)=>i).sort((a,b)=>qs[b]-qs[a]||a-b).slice(0,R),sum=new Map,results=[];
let cmp=(a,b,c,d)=>a*d>b*c;
for(let root of roots){let order=new Int32Array(n),depth=new Int16Array(n).fill(-1),parent=new Int32Array(n).fill(-1),count=1;order[0]=root;depth[root]=0;for(let i=0;i<count;i++){let a=order[i],x=s.masks[a];for(let b of bonds){let y=x&b;if(y===0||y===b)continue;let j=s.idx[x^b];if(depth[j]<0){depth[j]=depth[a]+1;order[count++]=j;parent[j]=a}else if(depth[j]===depth[a]+1&&(qs[a]>qs[parent[j]]||qs[a]===qs[parent[j]]&&a<parent[j]))parent[j]=a}}if(count!==n)throw Error("not connected");
let load=q.map((x,i)=>x*x*BigInt(depth[i])),num=0n,den=1n,maxEdge=null,maxDepth=0;for(let i=n-1;i>0;i--){let a=order[i],p=parent[a];if(p<0||depth[p]+1!==depth[a])throw Error("bad tree");let c=2n*q[a]*q[p],l=load[a];if(cmp(l,c,num,den)){num=l;den=c;maxEdge=[s.masks[a],s.masks[p]]}load[p]+=l;maxDepth=Math.max(maxDepth,depth[a]);let key=Math.min(a,p)*n+Math.max(a,p);sum.set(key,(sum.get(key)||0n)+l)}let A=0n,B=1n,K=null;for(let [key,l] of sum){let a=Math.floor(key/n),p=key%n,c=2n*q[a]*q[p];if(cmp(l,c,A,B)){A=l;B=c;K=[s.masks[a],s.masks[p]]}}results.push({root:s.masks[root],maxDepth,maxEdge,num:String(num),den:String(den),single:Number(den)/Number(num),combinedNum:String(A),combinedDen:String(B),combinedEdge:K,combinedGap:(results.length+1)*Number(B)/Number(A),distinctEdges:sum.size})}
return {n,results}}

function full(s){let Q=s.trials[0].q.map(BigInt),N=0n,H=0n,loN=null,loD=1n,hiN=null,hiD=1n,flips=0,checks=0;
for(let x of s.masks){let i=s.orb[x],q=Q[i],h=24n*q,near=0;for(let [a,b]of s.g.edges)if(((x>>a)^(x>>b))&1){let y=x^(1<<a)^(1<<b),j=s.orb[y];
if(j<0||s.idx[y]<0||((y^(1<<a)^(1<<b))!==x))throw Error("flip");h-=2n*(q+Q[j]);flips++;near++}if(loN===null||h*loD<loN*q){loN=h;loD=q}if(hiN===null||h*hiD>hiN*q){hiN=h;hiD=q}N+=q*q;H+=q*h;checks++}
return{N:String(N),H:String(H),loN:String(loN),loD:String(loD),hiN:String(hiN),hiD:String(hiD),flips,checks}}

function echObservables(w){
let g=makeGraph(2),N=20,hub=[...g.A,...g.B],insert=g.edgeSites.map(x=>x.E),hm=hub.reduce((s,i)=>s|(1<<i),0),pop=x=>{let t=0;while(x){t++;x&=x-1}return t},perm=(x,p)=>{let z=0;for(let i=0;i<20;i++)if(x>>i&1)z|=1<<p[i];return z},orb=new Int32Array(1<<20).fill(-1),Q=w.q.map(BigInt);
for(let i=0;i<w.rep.length;i++){let x=w.rep[i],todo=[x];if(orb[x]>=0)throw Error("rep");orb[x]=i;for(let j=0;j<todo.length;j++)for(let p of w.gens){let y=perm(todo[j],p);if(orb[y]<0){orb[y]=i;todo.push(y)}else if(orb[y]!==i)throw Error("orbit")}if(todo.length!==w.mult[i]||Math.min(...todo)!==x)throw Error("mult")}
let NN=0n,H=0n,K=0n,mA=0n,local=Array(20).fill(0n),cas=[0n,0n],cas2=[0n,0n],rows=0,links=0,casLinks=[0,0],groups=[hub,insert],pairs=groups.map(arr=>arr.flatMap((i,j)=>arr.slice(j+1).map(k=>[i,k]))),flip=(i,j)=> (1<<i)|(1<<j);
let full=[];for(let x=0;x<1<<20;x++)if(pop(x)===8){let i=orb[x];if(i<0)throw Error("coverage");let q=Q[i],sq=q*q,h=24n*q;for(let [a,b]of g.edges)if(((x>>a)^(x>>b))&1){h-=2n*(q+Q[orb[x^flip(a,b)]]);links++}NN+=sq;H+=q*h;K+=h*h;mA+=BigInt(4-pop(x&hm))*sq;for(let a=0;a<20;a++)local[a]+=BigInt(x>>a&1?-1:1)*sq;for(let j=0;j<2;j++){let v=BigInt(3*groups[j].length/2+pairs[j].length)*q;for(let [a,b]of pairs[j])if(((x>>a)^(x>>b))&1){v+=2n*(Q[orb[x^flip(a,b)]]-q);casLinks[j]++}cas[j]+=q*v;cas2[j]+=v*v}rows++}
return{N:String(NN),H:String(H),K:String(K),mA:String(mA),local:local.map(String),cas:cas.map(String),cas2:cas2.map(String),rows,links,casLinks,hub,insert,graph:g.edges,rep:w.rep.length}}

function echCert(r){
const F=10n**15n,T=10n**12n,div=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-div(-a,b),sqrt=n=>{if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}},rootup=(a,b)=>{let x=sqrt(a/b);return x*x*b===a?x:x+1n};
let N=BigInt(r.N),H=BigInt(r.H),K=BigInt(r.K),B=-37321113110372n,L=-37324613884677n,U=-37324613668222n,delta=N*K-H*H,dist=B*N-H*T;if(delta<0n||dist<=0n)throw Error("guard");let er=rootup(2n*delta*T*T*F*F,dist*dist),old=rootup(2n*(U-L)*F*F,B-U),ab=(x,d,norm)=>[div(BigInt(x)*F,d*N)-2n*norm*er,ceil(BigInt(x)*F,d*N)+2n*norm*er],ma=ab(r.mA,1n,4n),mb=[2n*F-ma[1],2n*F-ma[0]],sa=ab(r.cas[0],2n,20n),sb=ab(r.cas[1],2n,42n),sa2=ab(r.cas2[0],4n,400n),sb2=ab(r.cas2[1],4n,1764n);
let alpha1=[div(ma[0],2n),ceil(ma[1],2n)],alpha2=[div(6n*F+sa[0]-sb[1],12n),ceil(6n*F+sa[1]-sb[0],12n)],a=[alpha1[0]>alpha2[0]?alpha1[0]:alpha2[0],alpha1[1]<alpha2[1]?alpha1[1]:alpha2[1]],b=[F-a[1],F-a[0]],siteA=[div(a[0],4n),ceil(a[1],4n)],siteB=[div(b[0],6n),ceil(b[1],6n)],local=r.local.map(x=>ab(x,2n,1n)); // norm conservative1
let pA=ceil(sa2[1],400n),pB=ceil(sb2[1],1764n); // E[S²]^2 moment: at maximal S² eigen20 or42
return{F:String(F),N:r.N,H:r.H,K:r.K,delta:String(delta),dist:String(dist),er:String(er),old:String(old),alphaA:a.map(String),alphaB:b.map(String),alphaViaM:alpha1.map(String),alphaViaCasimir:alpha2.map(String),siteA:siteA.map(String),siteB:siteB.map(String),local:local.map(x=>x.map(String)),SA2:sa.map(String),SB2:sb.map(String),SA4:sa2.map(String),SB4:sb2.map(String),maxProbUpper:[String(pA),String(pB)],maxSpinDeficit:[String(20n*F-sa[1]),String(42n*F-sb[1])],rigidDeviation:String(div(4n*F,3n)+a[0])}}

function maxProject(w,r){
let g=makeGraph(2),hub=[...g.A,...g.B],hm=hub.reduce((s,i)=>s|(1<<i),0),bm=((1<<20)-1)^hm,pop=x=>{let k=0;while(x){k++;x&=x-1}return k},perm=(x,p)=>{let z=0;for(let i=0;i<20;i++)if(x>>i&1)z|=1<<p[i];return z},orb=new Int32Array(1<<20).fill(-1),q=w.q.map(BigInt);
for(let i=0;i<w.rep.length;i++){let a=[w.rep[i]];orb[a[0]]=i;for(let j=0;j<a.length;j++)for(let p of w.gens){let y=perm(a[j],p);if(orb[y]<0){orb[y]=i;a.push(y)}else if(orb[y]!==i)throw Error("orbit")}}
let A=new Map,B=new Map,J=Array(9).fill(0n),count=0;for(let x=0;x<1<<20;x++)if(pop(x)===8){let k=pop(x&hm),v=q[orb[x]];A.set(x&bm,(A.get(x&bm)||0n)+v);B.set(x&hm,(B.get(x&hm)||0n)+v);J[k]+=v;count++}
let choose=(n,k)=>{if(k<0||k>n)return 0n;let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);return z},gcd=(a,b)=>b?gcd(b,a%b):a,add=(x,y)=>{let z=x[0]*y[1]+y[0]*x[1],d=x[1]*y[1],g=gcd(z,d);return [z/g,d/g]},PA=[0n,1n],PB=[0n,1n],PAB=[0n,1n];
for(let [x,v]of A)PA=add(PA,[v*v,choose(8,8-pop(x))]);for(let [x,v]of B)PB=add(PB,[v*v,choose(12,8-pop(x))]);for(let k=0;k<=8;k++)PAB=add(PAB,[J[k]*J[k],choose(8,k)*choose(12,8-k)]);
let N=BigInt(r.N);return{count,groups:[A.size,B.size,9],sumJ:J.map(String),PA:[String(PA[0]),String(PA[1]*N)],PB:[String(PB[0]),String(PB[1]*N)],PAB:[String(PAB[0]),String(PAB[1]*N)]}}

function replayECH(donor){let w=donor.witnesses[0],r=echObservables(w),cert=echCert(r),p=maxProject(w,r),F=10n**15n,e=BigInt(cert.er),intervals={};for(let k of ["PA","PB","PAB"]){let [a,b]=p[k].map(BigInt);intervals[k]=[String(a*F/b-2n*e),String((a*F+b-1n)/b+2n*e)]}return{r,cert,p:{...p,intervals}}}