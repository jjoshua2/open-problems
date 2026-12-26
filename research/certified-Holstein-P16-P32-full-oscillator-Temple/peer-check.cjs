'use strict';
const fs=require('node:fs'),crypto=require('node:crypto'),assert=require('node:assert/strict'),path=require('node:path');
const root=__dirname;function get(p,s){const b=fs.readFileSync(path.join(root,p));const h=crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');assert.equal(h,s,p);return b.toString('utf8')}
function auditMoment(N,G,qs,p) {
const base=19n, last=base**BigInt(N-1), size=last*base, D=10n**12n;
const left=x=>x/base+(x%base)*last,right=x=>(x*base)%size+x/last;
const n0=x=>x%base;
const nbr=x=>[left(x),right(x),x+1n,...(n0(x)?[x-1n]:[])];
let list=[0n],seen=new Set(list),front=list.slice(),levels=[1];
for(let g=1;g<=G;g++){let next=[];for(const x of front)for(const y of nbr(x))if(!seen.has(y)){seen.add(y);next.push(y)}list.push(...next);front=next;levels.push(list.length)}
if(list.length!==qs.length)throw Error('support');
let q=new Map(list.map((x,i)=>[x,BigInt(qs[i])]));if([...q.values()].some(x=>x<=0n))throw Error('positive');
const ext=new Set();for(const x of list)for(const y of nbr(x))if(!seen.has(y))ext.add(y);
let factorial=[1n];for(let i=1;i<=G+1;i++)factorial.push(factorial.at(-1)*BigInt(i));
let Z=0n,H=0n,R=0n,leak=0n;
const get=x=>q.get(x)??0n;
function evalRow(x,isIn){let y=x,n=0n,f=1n;while(y){const d=y%base;n+=d;f*=factorial[Number(d)];y/=base}if(n>BigInt(G+1)||factorial[G+1]%f)throw Error('occupation');const w=factorial[G+1]/f;
const z=get(x),a=n*z-get(left(x))-get(right(x))-(n0(x)?n0(x)*get(x-1n):0n)-get(x+1n);R+=w*a*a;if(isIn){Z+=w*z*z;H+=w*z*a}else leak+=w*a*a;}
for(const x of list)evalRow(x,true);for(const x of ext)evalRow(x,false);
const varN=R*Z-H*H,den=p*Z-D*H,num=p*H-D*R;if(varN<0n||den<=0n)throw Error('Temple');
const floor=(x,y)=>x>=0n?x/y:-((-x+y-1n)/y),ceil=(x,y)=>-floor(-x,y);
return {N,gen:G,levels,leakN:ext.size,Z:String(Z),H:String(H),R:String(R),leak:String(leak),varianceNum:String(varN),varianceDen:String(Z*Z),Tn:String(num),Td:String(den),L:String(floor(num*D,den)),U:String(ceil(H*D,Z)),E24:String(ceil(H*10n**24n,Z)),var24:String(ceil(varN*10n**24n,Z*Z))};
}
function auditPole(N,gn,gd,e,L) {
const D=10n**15n,Cn=BigInt(N-1)*gn*gn,Cd=BigInt(N)*gd*gd;
const ceil=(x,y)=>{if(x<0n||y<=0n)throw Error('ceil');return (x+y-1n)/y};
const isqrt=n=>{if(n<0n)throw Error('sqrt');let x=0n,y=1n;while(y*y<=n)y*=2n;while(y-x>1n){let z=(x+y)/2n;if(z*z<=n)x=z;else y=z}return x};
function cs(N,j){j=((j%N)+N)%N;if(j>N/2)j=N-j;if(j===0)return[D,D];if(j===N/2)return[-D,-D];if(j===N/4)return[0n,0n];if(j>N/4){const [lo,hi]=cs(N,N/2-j);return[-hi,-lo]};const [l,h]=cs(N/2,j);let lo=isqrt((D+l)*D/2n),hi=isqrt(ceil((D+h)*D,2n));if(2n*hi*hi<(D+h)*D)hi++;if(2n*lo*lo>(D+l)*D||2n*hi*hi<(D+h)*D)throw Error('dyadic');return[lo,hi]}
if(Cn>2n*Cd||25n*Cd<Cn||L>25n|| (25n-L)**2n*Cd<100n*Cn||2n*Cd*D-Cn*D<=e*Cd)throw Error('tail');
function schur(d,m,b){let a=(L+BigInt(d))*D-e,rows=[];for(let j=24;j>=m;j--){a=(BigInt(j+d)*D-e)-ceil(Cn*BigInt(j+1)*D*D,Cd*a);rows.push(String(a));if(a<=0n)return{failed:j,rows}}return{rows,s:ceil(BigInt(b)*Cn*D*D,Cd*a)}}
let B=schur(0,2,2),S=schur(1,1,1);if(B.failed||S.failed)return{N,B,S};let sum=0n,min=null,diag=[],E=e-2n*D;for(let j=1;j<N;j++){let a=D-2n*cs(N,j)[1]-E-S.s;if(a<=0n)throw Error('negative diagonal');if(min===null||a<min)min=a;diag.push(String(a));sum+=ceil(D*D,a)}let rank=ceil((B.s>S.s?B.s-S.s:0n)*sum,BigInt(N-1)*D);if(rank>=D)throw Error('rank'); return {N,B,S,diag,min:String(min),rank:String(rank),p:String(E-ceil(gn*gn*D,BigInt(N)*gd*gd))};
}
const refs=[{"path":"official/chain_16_P_f1_w1_g1.json","sha":"11fd82cf955f61914c65ccc7a851215e6e2353bf"},{"path":"official/chain_16_P_f1_w1_g1.41421.json","sha":"ba61f7c81b89a5332b0a6ad41ded476cc966e032"},{"path":"official/chain_32_P_f1_w1_g1.json","sha":"bb72ccec29c94cce9107571d2d9d605d0137133f"},{"path":"official/chain_32_P_f1_w1_g1.41421.json","sha":"8bbdf9fedc1efae9c53a6d88d768ab4a0f677a2f"},{"path":"author/README.txt","sha":"45d4cc2a616fec7f1d5bfa47b1431cb2d42439d8"},{"path":"author/pole.txt","sha":"9065597b53a852134d5c81e471334882b319d3b3"},{"path":"author/pole_rows.txt","sha":"977a4919aaeb073302d0d18192f1be5c7e92d71c"},{"path":"author/moments.txt","sha":"84c270a11b5f96d49b2846eb32e786cc68e2bd1c"},{"path":"author/moment_rows.txt","sha":"67bb2ae75bf9ce5d0f6bee19552d18edda04ccd0"},{"path":"author/source.txt","sha":"a6e3b77750450ca035e887a8f12101ffb77d570b"},{"path":"author/index.txt","sha":"2fb2cd1ad5d16dc6ad12a770cd21e9c5c4a85998"},{"path":"author/controls.txt","sha":"1f11be7c49843f5ebcede585e806d1646740e684"},{"path":"author/manifest.json","sha":"4ab7091867a84788d493690c5cb3460a6c8b0841"}];for(const x of refs)get(x.path,x.sha);
const idx=JSON.parse(get('author/index.txt','2fb2cd1ad5d16dc6ad12a770cd21e9c5c4a85998'));assert.equal(idx.length,76);const groups={};for(const r of idx){const xs=JSON.parse(get('witness/'+r.sha+'.json',r.sha));assert.equal(xs.length,r.count);assert(xs.every(x=>typeof x==='string'&&/^[1-9][0-9]*$/.test(x)));const q=groups[r.name]??=[];assert.equal(q.length,r.start);q.push(...xs)}assert.equal(Object.values(groups).reduce((a,b)=>a+b.length,0),182654);
const specs=[[16,12,'P16g12',-2362500000000n],[16,14,'P16g14',-2362500000000n],[16,15,'P16g15',-2362500000000n],[32,14,'P32g14',-2331250000000n]];const moments=specs.map(([n,g,k,p])=>auditMoment(n,g,groups[k],p));assert.deepStrictEqual(moments,JSON.parse(get('author/moment_rows.txt','67bb2ae75bf9ce5d0f6bee19552d18edda04ccd0')));const D=10n**15n;const poles=[auditPole(16,1n,1n,-3n*D/10n,15n),auditPole(32,1n,1n,-3n*D/10n,15n),auditPole(16,141421356237n,100000000000n,-87n*D/100n,10n)];assert.equal(poles[0].p,'-2362500000000000');assert.equal(poles[1].p,'-2331250000000000');assert.equal(poles[2].B.failed,2);const result=JSON.parse(JSON.stringify({moments,poles},(_,x)=>typeof x==='bigint'?String(x):x));assert.deepStrictEqual(result,JSON.parse(fs.readFileSync(path.join(root,'peer-results.json'),'utf8')));console.log(JSON.stringify(result,null,2));
