function certifyFull(tr,old,expectedEdges){
const check=(c,m)=>{if(!c)throw Error(m)},C=[2,1,-1,-2,-1,1],mod=x=>(x+6)%6,xy=i=>[i%6,Math.floor(i/6)],pt=(x,y)=>6*mod(y)+mod(x),add=(i,j,sg=1)=>pt(i%6+sg*(j%6),Math.floor(i/6)+sg*Math.floor(j/6)),F=i=>C[i%6]+C[Math.floor(i/6)],powers=Array.from({length:36},(_,i)=>2**i),bb=powers.map(BigInt),pairs=[];
for(let i=0;i<36;i++)for(let j=i+1;j<36;j++)pairs.push([i,j]);
let P=new Map,pc=new Uint8Array(65536);for(let x=1;x<65536;x++)pc[x]=pc[x>>1]+(x&1);
const parity=x=>((pc[x%65536]+pc[Math.floor(x/65536)%65536]+pc[Math.floor(x/4294967296)])&1)?-1:1;
let nn=0,diagok=0;
for(let [i,j]of pairs){let m=new Map;
for(let d=0;d<36;d++){let a=add(i,d),b=add(j,d,-1);if(a===b)continue;let k=a<b?36*a+b:36*b+a;m.set(k,(m.get(k)||0)+(a<b?1:-1)*F(d));}
let list=[];for(let [a,b]of pairs){let w=m.get(36*a+b)||0,exact=add(a,b)===add(i,j)?F(add(a,i,-1))-F(add(a,j,-1)):0;check(w===exact,'literal CAR pair');if(w){nn++;if(a===i&&b===j){check(w===4-F(add(i,j,-1)),'diag');diagok++;}else list.push({a,b,w,bits:bb[a]|bb[b]})}}
P.set(i*36+j,list);}
const B=36,vd=B/36;
function occ(m){let n=BigInt(m),a=[];for(let i=0;i<36;i++)if(n&bb[i])a.push(i);check(a.length===13,'rank');return a;}
const FI=Array.from({length:36},(_,i)=>Array.from({length:36},(_,j)=>4-F(add(i,j,-1)))),FK=powers.map((_,i)=>-F(i));function diag(a){let K=0,I=0;for(let i=0;i<a.length;i++){K+=FK[a[i]];for(let j=0;j<i;j++)I+=FI[a[i]][a[j]];}return {K,I,H:B*K+I}}
let base=new Map(tr.basis.map((m,i)=>[m,tr.q[i]]));check(base.size===tr.basis.length&&tr.q.every(Number.isSafeInteger),'base unique');let moment=new Set([...base.keys()].map(m=>occ(m).reduce((s,j)=>add(s,j),0)));check(moment.size===1,'momentum');
function edges(m,fn,need=null){let a=occ(m),d=diag(a);if(!need||need.has(m))fn(m,d.H);let bmask=BigInt(m);for(let x=0;x<13;x++)for(let y=x+1;y<13;y++){let i=a[x],j=a[y],r=bmask^bb[i]^bb[j],rn=Number(r),sp=parity(m%powers[i])*parity((m-powers[i])%powers[j]);for(let {a:c,b:d,w,bits}of P.get(i*36+j)){if(r&bits)continue;let u=rn+powers[c]+powers[d];if(need&&!need.has(u))continue; // literal c†_c c†_d c_j c_i, rightmost applied first
let s=sp*parity(rn%powers[d])*parity((rn+powers[d])%powers[c]);fn(u,w*s);}}}
function safe(x){check(Number.isSafeInteger(x),'nonexact Number');return x;}
let index=new Map(tr.basis.map((m,i)=>[m,i])),S=new Set(tr.basis),n=tr.basis.length,Ptr=new Int32Array(n+1),Cidx=new Int32Array(expectedEdges),W=new Int8Array(expectedEdges),Dg=new Int32Array(n),cursor=0;
check(old.length===n&&old.every(Number.isSafeInteger),'old input');
for(let [i,m]of tr.basis.entries()){let neighbors=[],found=0;edges(m,(u,h)=>{check(Number.isSafeInteger(h),'edge');if(u===m){Dg[i]=h;found++;}else{check(h>=-128&&h<=127&&h!==0,'int8');neighbors.push([index.get(u),h]);}},S);check(found===1,'diag unique');neighbors.sort((a,b)=>a[0]-b[0]);let prev=-1;for(let [j,h]of neighbors){check(j!==undefined&&j>prev&&cursor<expectedEdges,'edge unique/cap');prev=j;Cidx[cursor]=j;W[cursor++]=h;}Ptr[i+1]=cursor;}
check(cursor===expectedEdges,'edge count');for(let i=0;i<n;i++)for(let k=Ptr[i];k<Ptr[i+1];k++){let j=Cidx[k],lo=Ptr[j],hi=Ptr[j+1];while(lo<hi){let m=(lo+hi)>>1;if(Cidx[m]<i)lo=m+1;else hi=m;}check(lo<Ptr[j+1]&&Cidx[lo]===i&&W[lo]===W[k],'transpose symmetry');}
function calc(q){let N=0n,H=0n,H2=0n;for(let i=0;i<n;i++){let x=BigInt(q[i]),y=BigInt(Dg[i])*x;N+=x*x;H2+=x*y;for(let k=Ptr[i];k<Ptr[i+1];k++){let j=Cidx[k],z=BigInt(q[j])*BigInt(W[k]);y+=z;if(j>i)H2+=2n*x*z;}H+=x*y;}check(H===H2,'direct undirected energy');let den=36n*N,num=H*10n**12n,up=num/den+(num%den>0n?1n:0n);return {N:String(N),H:String(H),den:String(den),up:String(up)}}
return {N:n,mom:[...moment][0],edges:cursor,bytes:Ptr.byteLength+Cidx.byteLength+W.byteLength+Dg.byteLength,allPairs:pairs.length**2,nonzeroPairs:nn,diagok,before:calc(old),after:calc(tr.q),symmetric:true};
}
function certifySelection(tr,expectedSelection,expectedN,expectedH){
const check=(c,m)=>{if(!c)throw Error(m)},C=[2,1,-1,-2,-1,1],mod=x=>(x+6)%6,xy=i=>[i%6,Math.floor(i/6)],pt=(x,y)=>6*mod(y)+mod(x),add=(i,j,sg=1)=>pt(i%6+sg*(j%6),Math.floor(i/6)+sg*Math.floor(j/6)),F=i=>C[i%6]+C[Math.floor(i/6)],powers=Array.from({length:36},(_,i)=>2**i),bb=powers.map(BigInt),pairs=[];
for(let i=0;i<36;i++)for(let j=i+1;j<36;j++)pairs.push([i,j]);
let P=new Map,pc=new Uint8Array(65536);for(let x=1;x<65536;x++)pc[x]=pc[x>>1]+(x&1);
const parity=x=>((pc[x%65536]+pc[Math.floor(x/65536)%65536]+pc[Math.floor(x/4294967296)])&1)?-1:1;
let nn=0,diagok=0;
for(let [i,j]of pairs){let m=new Map;
for(let d=0;d<36;d++){let a=add(i,d),b=add(j,d,-1);if(a===b)continue;let k=a<b?36*a+b:36*b+a;m.set(k,(m.get(k)||0)+(a<b?1:-1)*F(d));}
let list=[];for(let [a,b]of pairs){let w=m.get(36*a+b)||0,exact=add(a,b)===add(i,j)?F(add(a,i,-1))-F(add(a,j,-1)):0;check(w===exact,'literal CAR pair');if(w){nn++;if(a===i&&b===j){check(w===4-F(add(i,j,-1)),'diag');diagok++;}else list.push({a,b,w,bits:bb[a]|bb[b]})}}
P.set(i*36+j,list);}
const B=36,vd=B/36;
function occ(m){let n=BigInt(m),a=[];for(let i=0;i<36;i++)if(n&bb[i])a.push(i);check(a.length===13,'rank');return a;}
const FI=Array.from({length:36},(_,i)=>Array.from({length:36},(_,j)=>4-F(add(i,j,-1)))),FK=powers.map((_,i)=>-F(i));function diag(a){let K=0,I=0;for(let i=0;i<a.length;i++){K+=FK[a[i]];for(let j=0;j<i;j++)I+=FI[a[i]][a[j]];}return {K,I,H:B*K+I}}
let base=new Map(tr.basis.map((m,i)=>[m,tr.q[i]]));check(base.size===tr.basis.length&&tr.q.every(Number.isSafeInteger),'base unique');let moment=new Set([...base.keys()].map(m=>occ(m).reduce((s,j)=>add(s,j),0)));check(moment.size===1,'momentum');
function edges(m,fn,need=null){let a=occ(m),d=diag(a);if(!need||need.has(m))fn(m,d.H);let bmask=BigInt(m);for(let x=0;x<13;x++)for(let y=x+1;y<13;y++){let i=a[x],j=a[y],r=bmask^bb[i]^bb[j],rn=Number(r),sp=parity(m%powers[i])*parity((m-powers[i])%powers[j]);for(let {a:c,b:d,w,bits}of P.get(i*36+j)){if(r&bits)continue;let u=rn+powers[c]+powers[d];if(need&&!need.has(u))continue; // literal c†_c c†_d c_j c_i, rightmost applied first
let s=sp*parity(rn%powers[d])*parity((rn+powers[d])%powers[c]);fn(u,w*s);}}}
function safe(x){check(Number.isSafeInteger(x),'nonexact Number');return x;}
let action=new Map;for(let [m,c]of base)edges(m,(u,h)=>action.set(u,safe((action.get(u)||0)+safe(h*c))));
let N=0n,H=0n;for(let [m,c]of base){N+=BigInt(c)**2n;H+=BigInt(c)*BigInt(action.get(m)||0)}check(String(N)===expectedN&&String(H)===expectedH,'base exact');
let M=36n*N,threshold=10000000n,all=[],outside=0,predAll=0;
for(let [m,r]of action){if(base.has(m)||!r)continue;outside++;let d=BigInt(diag(occ(m)).H)*N-H;if(d<M)d=M;let rr=BigInt(r)**2n;if(threshold*rr<36n*d)continue;
let score=Number(rr)/Number(36n*d);predAll+=score;all.push({m,r,d,rr,score});}
const cmp=(a,b)=>{let l=a.rr*b.d,r=b.rr*a.d;return l>r?-1:l<r?1:a.m-b.m};all.sort(cmp);let sel=all.slice(0,10744),rows=sel.map(a=>[String(a.m),a.r,String(a.d)]);check(JSON.stringify(rows)===JSON.stringify(expectedSelection),'full exact ranked threshold');let predSelected=sel.reduce((s,a)=>s+a.score,0),predEx=all.slice(10744).reduce((s,a)=>s+a.score,0);
return {outside,qualified:all.length,selected:sel.length,excludedQualified:all.length-sel.length,predAll,predSelected,predExcluded:predEx,largest:sel[0].score,smallest:sel.at(-1).score,N:String(N),H:String(H),allPairs:pairs.length**2,nonzeroPairs:nn,diagok,selectedExact:true,threshold:"10000000*r^2 >= 36*d",lastQualified:all.at(-1).score};
}