function audit(qraw,phiraw){
const N=30, q=qraw.map(BigInt), phi=phiraw.map(BigInt), M=phi.length, Z=19917828612819310028573430960272843405899388753350656n,D=10n**12n,G=994987437107n,P=10n**25n;
if(q.length!==6000||M!==127||q.some(x=>x<=0n))throw Error("witness");
let key=x=>x.join(","),L=x=>x.slice(1).concat(x[0]),R=x=>[x[29],...x.slice(0,29)],plus=x=>{let y=x.slice();y[0]++;return y},minus=x=>{let y=x.slice();y[0]--;return y};
let states=[Array(30).fill(0)], idx=new Map([[key(states[0]),0]]),cursor=0;while(states.length<6000){let x=states[cursor++];for(let y of [L(x),R(x),plus(x),...(x[0]?[minus(x)]:[])]){let k=key(y);if(!idx.has(k)){idx.set(k,states.length);states.push(y)}if(states.length===6000)break}}
let f=[1n];for(let i=1;i<=25;i++)f.push(f.at(-1)*BigInt(i));let W=x=>f[18]/x.reduce((a,b)=>a*f[b],1n),lookup=x=>{let i=idx.get(key(x));if(i===undefined)throw Error("unseen");return i};
let edges=new Map;function edge(i,j,t){if(t===1&&i===j)return;let id=t+":"+i+":"+j;if(edges.has(id))return;let x=states[i],y=states[j];if(t===1){if(key(R(x))!==key(y)||W(x)!==W(y))throw Error("shift")}else if(key(plus(x))!==key(y)||W(x)!==W(y)*BigInt(y[0]))throw Error("source factorial");edges.set(id,{i,j,t,w:W(x)*q[i]*q[j]*(t?D:G)})}
for(let i=0;i<M;i++){let x=states[i];edge(i,lookup(R(x)),1);edge(lookup(L(x)),i,1);edge(i,lookup(plus(x)),0);if(x[0])edge(lookup(minus(x)),i,0)}
let A=Array.from(edges.values());if(A.length!==296)throw Error("census");
const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b);
const add=(a,b)=>[a[0]*b[1]+b[0]*a[1],a[1]*b[1]],mul=(a,c)=>[a[0]*c,a[1]],sub=(a,b)=>add(a,mul(b,-1n));
function atanInv(n,k){let s=[0n,1n];for(let i=0;i<k;i++)s=add(s,[i%2?-1n:1n,BigInt(2*i+1)*n**BigInt(2*i+1)]);return s}
let pil=sub(mul(atanInv(5n,16),16n),mul(atanInv(239n,17),4n)),piu=sub(mul(atanInv(5n,17),16n),mul(atanInv(239n,16),4n));
let kl=floor(pil[0]*P,pil[1]*15n),ku=ceil(piu[0]*P,piu[1]*15n);
function poly(a,m){let z=0n,den=P**BigInt(2*m)*f[2*m];for(let i=0;i<=m;i++)z+=(i%2?-1n:1n)*a**BigInt(2*i)*P**BigInt(2*(m-i))*(f[2*m]/f[2*i]);return [z,den]}
function cosInterval(l,u){let x=l<0n?-l:l,y=u<0n?-u:u,mal=x>y?x:y,mil=l<=0n&&u>=0n?0n:x<y?x:y;if(mal>2n*P)throw Error("cos range");let a=poly(mal,9),b=poly(mil,8);return [floor(a[0]*P,a[1]),ceil(b[0]*P,b[1])]}
function calc(sign){let lo=0n,hi=0n,maxAng=0n;for(let {i,j,t,w} of A){let l=t?kl:0n,u=t?ku:0n,delta=sign*((phi[j]??0n)-(phi[i]??0n))*(P/1000n),z0=cosInterval(l,u),z1=cosInterval(l+delta,u+delta);lo+=2n*w*(z0[0]-z1[1]);hi+=2n*w*(z0[1]-z1[0]);let m=[l+delta,u+delta].map(x=>x<0n?-x:x);for(let z of m)if(z>maxAng)maxAng=z}let den=Z*D*P;return {sign:String(sign),num:[String(lo),String(hi)],den:String(den),interval:[String(floor(lo*10n**12n,den)),String(ceil(hi*10n**12n,den))],maxAng:String(maxAng)}}
let a=calc(1n),wrong=calc(-1n),zero=calc(0n);let s=28n,d=15727n,c=17000n,shift=2800n,det=d*c*32n-100n*shift*(d+c)+100n*shift*shift,trace=d+c-2n*shift;if(det<=0n||trace<=0n||d<=shift)throw Error("rank");
return {cursor,states:states.length,M,edges:A.length,hops:A.filter(e=>e.t===1).length,sources:A.filter(e=>e.t===0).length,kl:String(kl),ku:String(ku),a,wrong,zero,rank:{trace:String(trace),det:String(det)},gapUpper12:String(33437077666n+BigInt(a.interval[1])),authorConservativeGapUpper12:String(33437077666n-18036562498n)}
}
const fs=require('fs');console.log(JSON.stringify(audit(JSON.parse(fs.readFileSync(process.argv[2])),JSON.parse(fs.readFileSync(process.argv[3]))),null,2));
