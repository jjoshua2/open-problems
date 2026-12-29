function audit(q0,qauthor,receipt){
const F=[1n,1n,2n,6n,24n],M=4;
const nkey=n=>n.reduce((s,x,i)=>s+x*5**i,0);
let tuples=[];function rec(n,left){if(n.length===8){tuples.push(n.slice());return}for(let k=0;k<=left;k++)rec([...n,k],left-k)}rec([],4);let tid=new Map(tuples.map((n,i)=>[nkey(n),i])),rk=tuples.map(n=>n.reduce((s,x)=>s+x,0)),fac=tuples.map(n=>n.reduce((s,x)=>s*F[x],1n));
let masks=[],occ={},adj={},hops=0,seam=0;for(let a=0;a<8;a++)for(let b=a+1;b<8;b++)for(let c=b+1;c<8;c++)for(let d=c+1;d<8;d++){let m=(1<<a)|(1<<b)|(1<<c)|(1<<d);masks.push(m);occ[m]=[a,b,c,d]}masks.sort((a,b)=>a-b);
for(let m of masks){adj[m]=[];for(let [i,v]of occ[m].entries())for(let step of[-1,1]){let w=(v+step+8)%8;if(occ[m].includes(w))continue;let rem=occ[m].filter(x=>x!==v),j=rem.filter(x=>x<w).length,wrap=Math.abs(v-w)===7;if((i+j+(wrap?1:0))%2)throw Error('CAR');hops++;if(wrap)seam++;adj[m].push(m^(1<<v)^(1<<w))}}
let chart=new Map, reps=[],sizes=[];const key=(m,t)=>m*495+t;
const trans=(m,t,dir,shift)=>{let n=Array(8).fill(0),v=0;for(let i=0;i<8;i++){let j=(dir*i+shift+8)%8;v|=(m>>i&1)<<j;n[j]=tuples[t][i]}return[m===v?v:v,tid.get(nkey(n))]};
for(let m of masks)for(let t=0;t<495;t++){if(chart.has(key(m,t)))continue;let q=reps.length,re=[key(m,t)],seen=new Set(re);reps.push([m,t]);for(let i=0;i<re.length;i++){let a=Math.floor(re[i]/495),b=re[i]%495;for(let [dir,s]of[[1,1],[-1,0]]){let [x,y]=trans(a,b,dir,s),id=key(x,y);if(!seen.has(id)){seen.add(id);re.push(id)}}}sizes.push(re.length);for(let k of re)chart.set(k,q)}
if(reps.length!==2253||chart.size!==34650||q0.length!==2253||qauthor.length!==2253)throw Error('chart');
q0=q0.map(BigInt);qauthor=qauthor.map(BigInt);
// exact vacuum projection via normally ordered uniform A†A: q'_n=Σ(-1)^j(S†)^j S^j/(8^j j!), scale 24*8^4
const lower=vec=>tuples.map((n,t)=>{if(rk[t]>=4)return 0n;let s=0n,k=nkey(n);for(let i=0;i<8;i++)s+=vec[tid.get(k+5**i)];return s});
const raise=vec=>tuples.map((n,t)=>{let s=0n,k=nkey(n);for(let i=0;i<8;i++)if(n[i])s+=BigInt(n[i])*vec[tid.get(k-5**i)];return s});
let projections=new Map;for(let m of new Set(reps.map(x=>x[0]))){let v=tuples.map((_,t)=>q0[chart.get(key(m,t))]),out=Array(495).fill(0n);
for(let j=0;j<=4;j++){let w=v.slice();for(let i=0;i<j;i++)w=raise(w);let c=(24n/F[j])*8n**BigInt(4-j)*(j%2?-1n:1n);for(let t=0;t<495;t++)out[t]+=c*w[t];v=lower(v)}projections.set(m,out)}
let q=reps.map(([m,t],i)=>{let v=projections.get(m)[t];if(v!==qauthor[i])throw Error('projection mismatch '+i);return v});
let guards=0;for(let m of masks)for(let t=0;t<495;t++)if(rk[t]<=3){let s=0n,k=nkey(tuples[t]);for(let i=0;i<8;i++)s+=q[chart.get(key(m,tid.get(k+5**i)))];if(s!==0n)throw Error('uniform');guards++}
const L=6144n;
function choose(n,j){return F[n]/(F[j]*F[n-j])}
let one=new Map;for(let m=0;m<=4;m++)for(let n=0;n<=4;n++)for(let v of[-3,0,3]){
let p=0n,d=1n;if(v===0)p=BigInt(m===n);else{d=2n**BigInt(m+n)*F[n];for(let j=0;j<=Math.min(m,n);j++){let sg=(n-j)%2?-1n:1n;p+=sg*choose(m,j)*(F[n]/F[n-j])*BigInt(v)**BigInt(m+n-2*j)*2n**BigInt(2*j)}}one.set(m+5*n+25*(v===-3?0:v===0?1:2),[p,d])}
let cache=new Map;
function expand(t,vs){let id=t+495*vs.reduce((s,v,i)=>s+(v===-3?0:v===0?1:2)*3**i,0);if(cache.has(id))return cache.get(id);let n=tuples[t],dest=n.slice(),non=[];for(let i=0;i<8;i++)if(vs[i])non.push(i);let cap=4-n.reduce((s,x,i)=>s+(vs[i]?0:x),0),out=[];
function go(j,left,p,d){if(j===non.length){if(p){if((p*L)%d)throw Error('scale');out.push([tid.get(nkey(dest)),p*L/d])}return}let i=non[j],v=vs[i],k=vs[i]===-3?0:2;for(let x=0;x<=left;x++){let [a,b]=one.get(x+5*n[i]+25*k);if(!a)continue;dest[i]=x;go(j+1,left-x,p*a,d*b)}}go(0,cap,1n,1n);cache.set(id,out);return out}
const disp=(m,n)=>Array.from({length:8},(_,i)=>3*((n>>i&1)-(m>>i&1)));
let a=Array(2253).fill(0n),D=Array.from({length:3},()=>Array(2253).fill(0n)),c1=0,c2=0;
for(let [j,[m,t]]of reps.entries()){let w=q[j]*BigInt(sizes[j]);for(let target of adj[m]){for(let [td,k]of expand(t,disp(m,target))){a[chart.get(key(target,td))]-=w*k;c1++}}
let paths=new Map;for(let y of adj[m])for(let target of adj[y])paths.set(target,(paths.get(target)||0)+1);
for(let [target,mult]of paths){let j=(m^target).toString(2).replace(/0/g,'').length/2;for(let [td,k]of expand(t,disp(m,target))){D[j][chart.get(key(target,td))]+=w*k*BigInt(mult);c2++}}}
for(let i=0;i<2253;i++){let s=BigInt(sizes[i]);if(a[i]%s||D.some(d=>d[i]%s))throw Error('orbit scatter invariant');a[i]/=s;for(let d of D)d[i]/=s}
let Z=0n,R=0n,hA=0n,hD=[0n,0n,0n],a2=0n;for(let i=0;i<2253;i++){let t=reps[i][1],w=BigInt(sizes[i])*24n/fac[t];Z+=w*q[i]*q[i];R+=w*q[i]*q[i]*BigInt(rk[t]);hA+=w*q[i]*a[i];for(let j=0;j<3;j++)hD[j]+=w*q[i]*D[j][i];a2+=w*a[i]*a[i]}
const got={Z,R,hA,hD,a2,L,count1:c1,count2:c2};for(let k of['Z','R','hA','hD','a2','L','count1','count2'])if(String(got[k])!==String(receipt.exact[k]))throw Error('mismatch '+k+' '+got[k]+' vs '+receipt.exact[k]);
return JSON.parse(JSON.stringify({...got,guards,reps:reps.length,expanded:chart.size,hops,seam,cache:cache.size},(_,v)=>typeof v==='bigint'?String(v):v))
}
function final(r){
const S=10n**50n,T=10n**15n;
const fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b);
const q=(a,b=1n)=>[fl(BigInt(a)*S,BigInt(b)),ce(BigInt(a)*S,BigInt(b))],add=([a,b],[c,d])=>[a+c,b+d],neg=([a,b])=>[-b,-a],sub=(a,b)=>add(a,neg(b));
function mul([a,b],[c,d]){let x=[a*c,a*d,b*c,b*d];return[fl(x.reduce((a,b)=>a<b?a:b),S),ce(x.reduce((a,b)=>a>b?a:b),S)]}
function div(a,[b,c]){if(b<=0n)throw Error('den');return mul(a,[fl(S*S,c),ce(S*S,b)])}
let ex=q(0),t=q(1);ex=t;for(let j=1;j<=80;j++){t=div(mul(t,q(9,4)),q(j));ex=j%2?sub(ex,t):add(ex,t)}t=div(mul(t,q(9,4)),q(81));ex=[ex[0]-t[1],ex[1]];let e2=mul(ex,ex);
let Z=BigInt(r.Z),R=BigInt(r.R),hA=BigInt(r.hA),hD=r.hD.map(BigInt),a2=BigInt(r.a2),L=6144n;
let HA=mul(q(hA,L*Z),ex),DD=add(q(hD[0],L*Z),add(mul(q(hD[1],L*Z),ex),mul(q(hD[2],L*Z),e2))),CA2=mul(q(a2,L*L*Z),e2),B=sub(DD,CA2),diag=add(sub(q(R,Z),q(9)),q(11965562034400n,10n**12n)),d=[q(2739310034400n,10n**12n)[0],q(2739312034400n,10n**12n)[1]],ray=sub(add(diag,HA),div(B,d));
function ticks([l,h]){return [fl(l*T,S),ce(h*T,S)]}
return JSON.parse(JSON.stringify({S,ex,e2,diag,HA,DD,CA2,B,d,ray,ticks:{diag:ticks(diag),HA:ticks(HA),DD:ticks(DD),CA2:ticks(CA2),B:ticks(B),ray:ticks(ray)}},(_,v)=>typeof v==='bigint'?String(v):v))
}
const fs=require('fs'); const r=audit(...process.argv.slice(2,5).map(x=>JSON.parse(fs.readFileSync(x,'utf8')))); console.log(JSON.stringify({moments:r,intervals:final(r)},(_,v)=>typeof v==='number'?String(v):v,2));
