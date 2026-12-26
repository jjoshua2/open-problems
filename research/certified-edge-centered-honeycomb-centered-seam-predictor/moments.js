function seamExperiment(q,selection){
const N=20,mask=(1<<N)-1,assert=(x,m)=>{if(!x)throw Error(m)},pop=x=>{let z=0;for(;x;x&=x-1)z++;return z},hub=Array.from({length:N},(_,i)=>i%5<2?1<<i:0).reduce((a,b)=>a|b,0),par=x=>pop(x)&1;
let words=[],ix=new Int32Array(1<<N).fill(-1),Q=[];for(let m=0;m<=mask;m++)if(pop(m)===8){ix[m]=words.length;words.push(m);Q.push(BigInt(q[words.length-1])*(par(m&hub)?-1n:1n));}assert(words.length===q.length&&Q.every(x=>x!==0n),'rank');
let norm=Q.reduce((s,x)=>s+x*x,0n),cache=new Map;const zero=[0,0,0,0,0]; // x0,z0,x1,z1,p
function local(x,z){if(par(x&z))return 0n;let k=x+','+z;if(cache.has(k))return cache.get(k);let s=0n;if(!x){for(let i=0;i<words.length;i++)s+=(par(words[i]&z)?-1n:1n)*Q[i]*Q[i];}else{for(let i=0;i<words.length;i++){let m=words[i],j=ix[m^x];if(j>i)s+=(par(m&z)?-2n:2n)*Q[i]*Q[j]}}cache.set(k,s);return s}
function mul(a,b){return[a[0]^b[0],a[1]^b[1],a[2]^b[2],a[3]^b[3],(a[4]+b[4]+2*(par(a[1]&b[0])+par(a[3]&b[2])))%4]}
function pword(i,t){let r=zero.slice(),j=i%N,k=Math.floor(i/N)*2,b=1<<j;if(t!==2)r[k]=b;if(t!==0)r[k+1]=b;if(t===1)r[4]=1;return r}
function bond(i,j){return[0,1,2].map(t=>mul(pword(i,t),pword(j,t)))}
function ex(a){if(a[4]%2)return 0n;let z=local(a[0],a[1])*local(a[2],a[3]);return a[4]===2?-z:z}
function graph(L){let e=[],site=(x,y,t)=>5*((x+L)%L*L+(y+L)%L)+t;for(let x=0;x<L;x++)for(let y=0;y<L;y++)for(let t=0;t<3;t++){let E=site(x,y,2+t);e.push([site(x,y,0),E],[site(x-(t===1?1:0),y-(t===2?1:0),1),E])}assert(new Set(e.map(x=>x.slice().sort((a,b)=>a-b).join())).size===6*L*L,'graph');return e}
function tile(i,L){let t=i%5,v=(i-t)/5,y=v%L,x=(v-y)/L;return {x:x>>1,y:y>>1,i:5*((x%2)*2+y%2)+t}}
function group(g,axis){let along=axis===0?g.x:g.y,other=axis===0?g.y:g.x,idx=along>>1,s=along%2;return {key:idx+','+other,s,i:g.i+20*s,along}}
const gdc=(a,b)=>{if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a},R=(a,b=1n)=>{let g=gdc(a,b);return[a/g,b/g]},add=([a,b],[c,d])=>R(a*d+b*c,b*d),mulR=([a,b],[c,d])=>R(a*c,b*d),cmp=([a,b],[c,d])=>a*d-c*b,ceil=(a,b)=>a>=0n?(a+b-1n)/b:-((-a)/b),disp=([a,b])=>String(ceil(a*10n**12n,b));
let polyCache=new Map;
function polys(K,w){let key=K.map(a=>a.join()).join(';')+'|'+w.join();if(polyCache.has(key))return polyCache.get(key);let c0=ex(w),c1=0n,c2=0n;for(let a of K){c1+=ex(mul(a,w))+ex(mul(w,a));for(let b of K)c2+=ex(mul(mul(a,w),b))}let r=[c0,c1,c2];polyCache.set(key,r);return r}
function evalPol(K,w,d){let [a,b,c]=polys(K,w);return a*d*d-b*d+c}
function plan(L,axis,nseam,den){let es=graph(L),all=Array.from({length:5*L*L},(_,i)=>group(tile(i,L),axis)),groups=new Map;for(let a of all){let g=groups.get(a.key)||{sites:[],sel:[]};g.sites.push(a.i);groups.set(a.key,g)}
for(let [u,v]of es){let a=all[u],b=all[v];if(a.key===b.key&&a.s===0&&b.s===1)groups.get(a.key).sel.push([a.i,b.i]);}
for(let [key,g] of groups){g.pair=g.sites.length===40;assert(g.pair||g.sites.length===20,'size');assert(g.pair?g.sel.length===2:g.sel.length===0,'seam select');g.sel.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);g.K=g.sel.slice(0,nseam).flatMap(([a,b])=>bond(a,b));g.Z=new Map;g.den=g.pair?evalPol(g.K,zero,den):norm;assert(g.den>0n,'norm');if(!g.pair)assert(g.sites.every(i=>i<20),'singleton');}
function z(g,i){if(!g.Z.has(i)){let v=g.pair?evalPol(g.K,pword(i,2),den):local(0,1<<i);g.Z.set(i,R(v,g.den))}return g.Z.get(i)}
let E=R(0n),inside=0,outside=0,between=0,inner=[0n,0n,0n],outer=[],single=0n;
for(let [u,v]of es){let a=all[u],b=all[v],A=groups.get(a.key),B=groups.get(b.key);if(a.key===b.key){inside++;if(a.s!==b.s)between++;let x=0n;if(A.pair){for(let w of bond(a.i,b.i)){x+=evalPol(A.K,w,den);let p=polys(A.K,w);for(let j=0;j<3;j++)inner[j]+=p[j]}}else{for(let w of bond(a.i,b.i))x+=local(w[0],w[1])*(w[4]===2?-1n:1n)}if(!A.pair)single+=x;E=add(E,R(x,A.den));}else{outside++;E=add(E,mulR(z(A,a.i),z(B,b.i)));outer.push([A.pair?polys(A.K,pword(a.i,2)).map(String):[String(local(0,1<<a.i))],B.pair?polys(B.K,pword(b.i,2)).map(String):[String(local(0,1<<b.i))]])}}
assert(inside+outside===es.length,'cover');
let e=R(E[0],E[1]*BigInt(20*L*L));return{mom:{inner:inner.map(String),single:String(single),outer,D:polys([...groups.values()].find(g=>g.pair).K,zero).map(String)},L,axis,nseam,den:String(den),groups:groups.size,pairs:[...groups.values()].filter(g=>g.pair).length,singletons:[...groups.values()].filter(g=>!g.pair).length,inside,between,outside,sel:[...new Set([...groups.values()].map(g=>JSON.stringify(g.sel)))].map(JSON.parse),E:E.map(String),site:e.map(String),upper:disp(e),rawTotal:disp(E)}
}
let rows=[];for(let axis of selection.axes)for(let n of [0,...selection.oneBoth])for(let den of (n?selection.den:[1]))for(let L of selection.L)rows.push(plan(L,axis,n,BigInt(den)));
let best=selection.L.map(L=>rows.filter(x=>x.L===L).reduce((a,b)=>cmp(a.site.map(BigInt),b.site.map(BigInt))<=0n?a:b));
return {norm:String(norm),cache:cache.size,polys:polyCache.size,rows,best};
}