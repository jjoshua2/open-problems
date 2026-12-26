function independent(tr){
const check=(c,m)=>{if(!c)throw Error(m)},C=[2,1,-1,-2,-1,1],mod=x=>(x+6)%6,xy=i=>[i%6,Math.floor(i/6)],pt=(x,y)=>6*mod(y)+mod(x),add=(i,j,sg=1)=>pt(i%6+sg*(j%6),Math.floor(i/6)+sg*Math.floor(j/6)),F=i=>C[i%6]+C[Math.floor(i/6)],powers=Array.from({length:36},(_,i)=>2**i),bb=powers.map(BigInt),pairs=[];
for(let i=0;i<36;i++)for(let j=i+1;j<36;j++)pairs.push([i,j]);
let P=new Map,pc=new Uint8Array(65536);for(let x=1;x<65536;x++)pc[x]=pc[x>>1]+(x&1);
const parity=x=>((pc[x%65536]+pc[Math.floor(x/65536)%65536]+pc[Math.floor(x/4294967296)])&1)?-1:1;
let nn=0,diagok=0;
for(let [i,j]of pairs){let m=new Map;
for(let d=0;d<36;d++){let a=add(i,d),b=add(j,d,-1);if(a===b)continue;let k=a<b?36*a+b:36*b+a;m.set(k,(m.get(k)||0)+(a<b?1:-1)*F(d));}
let list=[];for(let [a,b]of pairs){let w=m.get(36*a+b)||0,exact=add(a,b)===add(i,j)?F(add(a,i,-1))-F(add(a,j,-1)):0;check(w===exact,'literal CAR pair');if(w){nn++;if(a===i&&b===j){check(w===4-F(add(i,j,-1)),'diag');diagok++;}else list.push({a,b,w,bits:bb[a]|bb[b]})}}
P.set(i*36+j,list);}
const B=tr.V==='1'?36:360,vd=B/36;
function occ(m){let n=BigInt(m),a=[];for(let i=0;i<36;i++)if(n&bb[i])a.push(i);check(a.length===13,'rank');return a;}
function diag(a){let K=0,I=0;for(let i=0;i<a.length;i++){K-=F(a[i]);for(let j=0;j<i;j++)I+=4-F(add(a[i],a[j],-1));}return {K,I,H:B*K+I}}
let base=new Map(tr.basis.map((m,i)=>[m,tr.q[i]]));check(base.size===tr.basis.length&&tr.q.every(Number.isSafeInteger),'base unique');let moment=new Set([...base.keys()].map(m=>occ(m).reduce((s,j)=>add(s,j),0)));check(moment.size===1,'momentum');
function edges(m,fn,need=null){let a=occ(m),d=diag(a);if(!need||need.has(m))fn(m,d.H);let bmask=BigInt(m);for(let x=0;x<13;x++)for(let y=x+1;y<13;y++){let i=a[x],j=a[y],r=bmask^bb[i]^bb[j],rn=Number(r),sp=parity(m%powers[i])*parity((m-powers[i])%powers[j]);for(let {a:c,b:d,w,bits}of P.get(i*36+j)){if(r&bits)continue;let u=rn+powers[c]+powers[d];if(need&&!need.has(u))continue; // literal c†_c c†_d c_j c_i, rightmost applied first
let s=sp*parity(rn%powers[d])*parity((rn+powers[d])%powers[c]);fn(u,w*s);}}}
function safe(x){check(Number.isSafeInteger(x),'nonexact Number');return x;}
let action=new Map;for(let [m,c]of base)edges(m,(u,h)=>action.set(u,safe((action.get(u)||0)+safe(h*c))));
let N=0n,H=0n;for(let [m,c]of base){N+=BigInt(c)**2n;H+=BigInt(c)*BigInt(action.get(m)||0)}
const M=BigInt(B)*N,dc=BigInt(vd),DA=1250n*dc*M,DJ=M,excluded=[];
for(let [m,r]of action)if(!base.has(m)&&r){let {K,H:h}=diag(occ(m)),A=((1250n*dc-125n)*BigInt(K)-1854n)*M-1250n*dc*H,J=BigInt(h)*N-H;excluded.push({m,r,x:BigInt(r)**2n,A:A>DA?A:DA,J:J>DJ?J:DJ});}
function top(k){let cap=1343,heap=[];
let better=(a,b)=>{let x=k==='generic'?a.x:a.x*b[k],y=k==='generic'?b.x:b.x*a[k];return x>y||(x===y&&a.m<b.m)};
let swap=(i,j)=>{[heap[i],heap[j]]=[heap[j],heap[i]]};for(let a of excluded){if(heap.length<cap){let j=heap.push(a)-1;while(j>0){let i=(j-1)>>1;if(!better(heap[i],heap[j]))break;swap(i,j);j=i;}}else if(better(a,heap[0])){heap[0]=a;let i=0;while(i*2+1<heap.length){let j=i*2+1;if(j+1<heap.length&&better(heap[j],heap[j+1]))j++;if(!better(heap[i],heap[j]))break;swap(i,j);i=j;}}}
return heap.sort((a,b)=>better(a,b)?-1:better(b,a)?1:0);}
let sets={generic:top('generic'),A:top('A'),J:top('J')};
function round(a,b){let aa=a<0n?-a:a,quo=aa/b,rem=aa%b;if(2n*rem>=b)quo++;return a<0n?-quo:quo;}
let combos=[['generic','generic'],['A','A'],['J','J'],['A','generic'],['J','generic'],['generic','A'],['generic','J']],vectors=combos.map(([sel,w])=>new Map(sets[sel].map(a=>[a.m,safe(w==='generic'?a.r:Number(round(BigInt(a.r)*1000n*(w==='A'?DA:DJ),a[w])))])));
let union=new Set([...base.keys()]);for(let v of vectors)for(let m of v.keys())union.add(m);let outsideUnion=new Set([...union].filter(m=>!base.has(m)));
let R=vectors.map(()=>({n:0n,C:0n,Calt:0n,D:0n}));for(let m of outsideUnion){let vs=vectors.map(v=>BigInt(v.get(m)||0));for(let v=0;v<7;v++){R[v].n+=vs[v]**2n;R[v].C+=vs[v]*BigInt(action.get(m)||0)}edges(m,(u,h)=>{let hh=BigInt(h);if(base.has(u)){let c=BigInt(base.get(u))*hh;for(let v=0;v<7;v++)if(vs[v])R[v].Calt+=vs[v]*c;}else{for(let v=0;v<7;v++)if(vs[v]&&vectors[v].has(u))R[v].D+=vs[v]*BigInt(vectors[v].get(u))*hh;}},union);}
const result=R.map((r,i)=>{let [selection,weight]=combos[i];check(r.C===r.Calt,'symmetry');let denom=10n**10n,psd=e=>{let x=H*denom-e*BigInt(B)*N,y=r.D*denom-e*BigInt(B)*r.n,z=r.C*denom;return x>=0n&&y>=0n&&x*y>=z*z};let low=-100n*denom,high=100n*denom;check(psd(low)&&!psd(high),'bracket');while(high-low>1n){let mid=(low+high)/2n;if(psd(mid))low=mid;else high=mid;}return {selection,weight,n:String(r.n),C:String(r.C),D:String(r.D),range:[String(low),String(high)],nonzero:[...vectors[i].values()].filter(x=>x!==0).length};});
let supports=Object.fromEntries(Object.entries(sets).map(([k,v])=>[k,v.map(x=>[String(x.m),x.r])]));
let intersection={Ag:sets.A.filter(x=>sets.generic.some(y=>y.m===x.m)).length,Jg:sets.J.filter(x=>sets.generic.some(y=>y.m===x.m)).length,AJ:sets.A.filter(x=>sets.J.some(y=>y.m===x.m)).length};
return {V:tr.V,baseN:String(N),baseH:String(H),scale:String(B),allPairs:pairs.length**2,nonzeroPairs:nn,diagok,momentum:[...moment],outside:excluded.length,cap:1343,intersection,result,supports};
}