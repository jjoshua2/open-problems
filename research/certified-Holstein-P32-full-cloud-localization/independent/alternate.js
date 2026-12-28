function audit(spec,q){
const N=32,G=14,S=10n**30n,R=10n**12n,F=[1n];for(let i=1;i<=G+1;i++)F.push(F.at(-1)*BigInt(i));
const mask=(1n<<128n)-1n, low=15n, rotL=x=>(x>>4n)|((x&low)<<124n),rotR=x=>((x<<4n)&mask)|(x>>124n);
let all=[0n],ix=new Map([[0n,0]]),p=0,ends=[1];for(let g=1;g<=G;g++){let e=all.length;for(;p<e;p++){let x=all[p];for(let y of [rotL(x),rotR(x),x+1n,...(x&low?[x-1n]:[])])if(!ix.has(y)){ix.set(y,all.length);all.push(y)}}ends.push(all.length)}
if(JSON.stringify(ends)!==JSON.stringify(spec.row.levels)||q.length!==all.length)throw Error('census');
let Z=0n,A=0n,B=0n,C=0n,local=0n,by=[0n,0n,0n,0n],counts=[0,0,0,0],H=0n,K=0n,leak=0n;
const sc=BigInt(spec.scale),coupling=spec.group?1414213562370n:1n,action=new Map();
const add=(x,v)=>action.set(x,(action.get(x)||0n)+v);
function scan(x){let total=0,f=1n,bits=0n;for(let j=0;j<N;j++){let n=Number(x&low);x>>=4n;f*=F[n];total+=n;if(n)bits|=1n<<BigInt(j)}return {total,f,bits}}
for(let i=0;i<all.length;i++){let x=all[i],v=BigInt(q[i]),{total,f,bits}=scan(x),w=F[G+1]/f*v*v;if(F[G+1]%f)throw Error('factorial');Z+=w;
if(bits){C+=w;let eligible=(1n<<32n)-1n;for(let j=0;j<32;j++)if(bits>>BigInt(j)&1n)eligible&=(1n<<BigInt(j))|(1n<<BigInt((j+31)%32))|(1n<<BigInt((j+1)%32));let n=eligible.toString(2).replace(/0/g,'').length;if(n>3)throw Error('count');counts[n]++;by[n]+=w;B+=BigInt(n)*w;if(eligible&1n)A+=w;if(bits&1n)local+=w}
add(x,BigInt(total)*sc*v);add(rotL(x),-sc*v);add(rotR(x),-sc*v);let n=x&low;add(x+1n,-coupling*(n+1n)*v);if(n)add(x-1n,-coupling*v)}
let outN=0;for(let [x,v] of action){let {f}=scan(x),w=F[G+1]/f;if(F[G+1]%f)throw Error('exterior factorial');K+=w*v*v;if(ix.has(x))H+=w*v*BigInt(q[ix.get(x)]);else {outN++;leak+=w*v*v}}
for(let [k,v]of Object.entries({Z,H,R:K,leak,leakN:outN}))if(String(v)!==String(spec.row[k]))throw Error(k+' '+v);
const V=Z*K-H*H,dist=BigInt(spec.pole)*sc*Z-H*R;
const sqrt=n=>{if(n<0n)throw Error('negative');if(n<2n)return n;let a=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let b=(a+n/a)>>1n;if(b>=a)return a;a=b}};
const fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),sr=(a,b,up)=>{let r=sqrt(a/b);return up&&r*r*b!==a?r+1n:r};
let delta=sr(V*R*R*S*S,dist*dist,true);
if(V<0n||dist<=0n)throw Error('pole');
const prob=(x,den)=>[fl(S*x,den),ce(S*x,den)],effect=(x,den,r,d)=>{let a=prob(x,den),e=ce(delta*r,d);return[a[0]-e,a[1]+e]};
const event=x=>{let p=prob(x,Z),old=effect(x,Z,1n,1n),D=ce(delta*delta,S),F=S-D;if(D>p[0]||D>S-p[1])throw Error('angle domain');let l=sr(p[0]*F,1n,false)-sr((S-p[0])*D,1n,true),u=sr(p[1]*F,1n,true)+sr((S-p[1])*D,1n,true);let lo=l<0n?0n:fl(l*l,S),hi=u>S?S:ce(u*u,S);return{old,sharp:[lo>old[0]?lo:old[0],hi<old[1]?hi:old[1]]}};
const aa=event(A),cc=event(C),bb=effect(B,32n*Z,3n,32n),signed=effect(32n*A-2n*B,32n*Z,36n,32n);
const div=(a,b)=>{if(b[0]<=0n)throw Error('den');return[fl(a[0]*S,b[1]),ce(a[1]*S,b[0])]},diff=a=>[a[0]-2n*bb[1],a[1]-2n*bb[0]];
return JSON.parse(JSON.stringify({tag:spec.tag,Z,A,B,C,local,by,counts,V,dist,delta,aa,bb,cc,ac:div(aa.sharp,cc.sharp),bc:div(bb,cc.sharp),signed,standard:diff(aa.old),sharpDiff:diff(aa.sharp),ratio:div(aa.sharp,bb)},(_,v)=>typeof v==='bigint'?String(v):v))}

const fs=require('fs');const [spec,w,s,expected]=process.argv.slice(2).map(x=>JSON.parse(fs.readFileSync(x,'utf8')));const rows=spec.filter(x=>x.N===32).map((x,i)=>audit(x,[w,s][i]));if(JSON.stringify(rows)!==JSON.stringify(expected))throw Error('rows');const [a,b]=rows,T=10n**30n;if(rows.some(x=>BigInt(x.signed[0])<=0n||BigInt(x.ratio[0])<2n*T))throw Error('local');if(BigInt(b.aa.sharp[0])-BigInt(a.aa.sharp[1])<T/10n)throw Error('primary');if(BigInt(b.ac[1])-BigInt(a.ac[0])>=T/20n)throw Error('conditional nonwin');console.log(JSON.stringify(rows,null,2));
