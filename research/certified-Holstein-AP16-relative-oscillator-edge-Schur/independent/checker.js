
const S=10n**10n,G=3n;
const assert=(x,m)=>{if(!x)throw Error(m)},floor=(a,b)=>{assert(b>0n,"den");return a>=0n?a/b:-((-a+b-1n)/b)},ceil=(a,b)=>-floor(-a,b),min=(a,b)=>a===null||b<a?b:a,max=(a,b)=>a===null||b>a?b:a;
function pop(x){let s=0;while(x){x&=x-1;s++}return s}
function graph(L,N,boundary){let masks=[];for(let x=0;x<1<<L;x++)if(pop(x)===N)masks.push(x);const ix=new Map(masks.map((x,k)=>[x,k])),edges=[],adj=masks.map(()=>[]);let seams=0;
 for(let k=0;k<masks.length;k++){let x=masks[k];for(let i=0;i<L;i++){let j=(i+1)%L,a=x>>i&1,b=x>>j&1;if(a===b)continue;let from=a?i:j,to=a?j:i,y=x^(1<<from),fermion=(pop(x&((1<<from)-1))+pop(y&((1<<to)-1)))%2?-1:1;
 let twist=i===L-1&&boundary==="A"?-1:1;assert(fermion*twist===1,"nonstoquastic seam");y|=1<<to;let l=ix.get(y);assert(l!==undefined,"mask");
 adj[k].push(l);if(i===L-1)seams++;if(k<l)edges.push({k,l,i,j})}}
 assert(edges.length*2===adj.reduce((s,x)=>s+x.length,0),"edge count");return {masks,edges,adj,seams}
}
function syl(B,D,M,parity){
 // Scale matrix by 8: finite tridiagonal plus one artificial scalar tail. Exact forward leading determinants.
 let detPrev=1n,det=0n,firstBad=-1,steps=0,minsign=1;
 let Tail8=B*BigInt(4*(M+1)-11)-8n*D;assert(Tail8>0n,"tail denominator");
 let diag0=B*9n+2n*G*S*BigInt(1-parity)-8n*D;det=diag0;steps++;if(det<=0n)firstBad=0;
 for(let n=1;n<=M+1;n++){let diag=n===M+1?Tail8:B*BigInt(8*n+9)+2n*G*S*BigInt(1-parity*(-1)**n)-8n*D;let next=diag*det-72n*B*B*BigInt(n)*detPrev;if(next<=0n&&firstBad<0)firstBad=n;detPrev=det;det=next;steps++}
 return {ok:firstBad<0,firstBad,steps,terminalSign:det<0n?-1:det===0n?0:1}
}
function directed(B,D,M,parity){
 let u=floor(B*BigInt(4*(M+1)-11),8n)-D,m=null,c=0;
 if(u<=0n)return {ok:false,pivots:c,min:m};
 for(let n=M;n>=0;n--){
 // independent quotient/remainder subtraction: diagonal floor vs upper integer reciprocal correction.
 let h=(B*BigInt(8*n+9))/8n+G*S*BigInt(1-parity*(-1)**n)/4n-D;
 let x=9n*B*B*BigInt(n+1),y=8n*u,rem=x%y,upper=x/y+(rem===0n?0n:1n);
 u=h-upper;m=min(m,u);c++;if(u<=0n)return {ok:false,pivots:c,min:m};
 }return {ok:true,pivots:c,min:m}
}
function run(data){
 const L=16,N=8,geom=graph(L,N,"A"),{edges,adj,masks,seams}=geom,q=data.q.map(x=>{assert(Number.isSafeInteger(x)&&x>0,"q");return BigInt(x)}),p=data.p.map(x=>{assert(Number.isSafeInteger(x)&&x>0,"p");return BigInt(x)});
 assert(masks.length===12870&&edges.length===54912&&q.length===masks.length&&p.length===masks.length&&data.edges.length===edges.length,"geometry/witness");
 for(let [b,d] of data.edges)assert(Number.isSafeInteger(b)&&b>0&&Number.isSafeInteger(d)&&d>=0,"edge weights");
 let cap=Array(q.length*L).fill(0n),baseL=null,baseU=null;
 for(let k=0;k<q.length;k++){let n=-S*adj[k].reduce((z,l)=>z+q[l],0n);baseL=min(baseL,floor(n,q[k]));baseU=max(baseU,ceil(n,q[k]));}
 for(let index=0;index<edges.length;index++){let {k,l,i,j}=edges[index],B=BigInt(data.edges[index][0]);for(let [u,v] of [[k,l],[l,k]]){cap[u*L+i]+=B*q[v];cap[u*L+j]+=B*q[v]}}
 let capmin=null;for(let k=0;k<q.length;k++)for(let i=0;i<L;i++){let z=S*q[k]-cap[k*L+i];assert(z>=0n,"capacity");capmin=min(capmin,z)}
 function scenario(M,delta){
  let cache=new Map,dirMin=null,dirPivots=0,dirBad=0,exactBad=0,exactSteps=0,exactAtTail=0,badEdge=0,parityBad=[0,0],exactParityBad=[0,0],V=Array(q.length).fill(0n);
  for(let index=0;index<edges.length;index++){let {k,l}=edges[index],B=BigInt(data.edges[index][0]),D=BigInt(data.edges[index][1])+delta;assert(D>=0n,"reserve");let val=cache.get(B+","+D);
   if(!val){val=[1,-1].map(parity=>({dir:directed(B,D,M,parity),exact:syl(B,D,M,parity)}));cache.set(B+","+D,val)}
   let badAny=false;for(let i=0;i<2;i++){let {dir,exact}=val[i];dirPivots+=dir.pivots;dirMin=min(dirMin,dir.min);exactSteps+=exact.steps;if(!dir.ok){dirBad++;parityBad[i]++}if(!exact.ok){exactBad++;exactParityBad[i]++;badAny=true;if(exact.firstBad===M+1)exactAtTail++}assert(!dir.ok||exact.ok,"directed falsely positive")}
   if(badAny)badEdge++;
   V[k]+=floor(D*q[l],q[k]);V[l]+=floor(D*q[k],q[l]);
  }
  let minEff=null,maxEff=null;
  for(let k=0;k<q.length;k++){let n=-(4n-G)*adj[k].reduce((z,l)=>z+p[l],0n)*S,eff=V[k]+floor(n,4n*p[k]);minEff=min(minEff,eff);maxEff=max(maxEff,eff)}
  let lower=-18n*S+floor(G*baseL,4n)+minEff;
  return {L,N,pass:5,M,states:q.length,edges:edges.length,capacityRows:cap.length,minCapacity:String(capmin),pivots:dirPivots,minPivot:String(dirMin),bad:dirBad,base:[String(baseL),String(baseU)],effective:[String(minEff),String(maxEff)],lower:dirBad?null:String(lower),exactSylvester:{uniqueEdges:cache.size,steps:exactSteps,bad:exactBad,firstBadAtTail:exactAtTail,badEdges:badEdge,parityBad:exactParityBad},directedParityBad:parityBad};
 }
 return {seams,base:[String(baseL),String(baseU)],minCapacity:String(capmin),a:scenario(24,0n),b:scenario(8,0n),c:scenario(8,-1000000n),boost:scenario(24,10000n)}
}

const fs=require('fs'),crypto=require('crypto'),path=require('path');
function read(p,sha){let b=fs.readFileSync(p);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==sha)throw Error('Git blob '+p);return JSON.parse(b)}
let dir=process.argv[2],index=read(path.join(dir,'index.json'),'71155852c3d86170dadeefd5b241761e84199a67'),out={};if(index.L!==16||index.N!==8||index.boundary!=='A'||index.pass!==5)throw Error('scope');
for(let key of ['q','p','edges']){out[key]=[];for(let c of index[key]){if(out[key].length!==c.offset)throw Error('offset');let a=read(path.join(dir,c.name),c.sha);if(a.length!==c.count)throw Error('count');out[key].push(...a)}}
let result=run(out),expected=read(path.join(dir,'rows.json'),'42db66d45d83abac0d00c789d42c4a8a21b331a4'),controls=read(path.join(dir,'controls.json'),'1e472d0707946cdc4d574dca86f49f31518963f1');
for(let key of ['a','b','c'])for(let k of Object.keys(expected[key]))if(JSON.stringify(result[key][k])!==JSON.stringify(expected[key][k]))throw Error('row '+key+k);
for(let k of Object.keys(controls.boosted))if(JSON.stringify(result.boost[k])!==JSON.stringify(controls.boosted[k]))throw Error('boost '+k);
console.log(JSON.stringify(result,null,2));
