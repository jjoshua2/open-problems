// Node 20+; usage node verify.js historical-index.json witness-index.json witness-dir [--proposal]
// Each witness chunk named <SHA>.json; exact Git SHA verification.
const fs=require('fs'),crypto=require('crypto'),path=require('path'),notify=x=>console.error(JSON.stringify(x));
function check5(q,L=-3090000000000n){const D=10n**12n,G=1148912529310n,N=5,M=18;function ceil(a,b){if(a<0n||b<=0n)throw Error("domain");return(a+b-1n)/b}const s=65n,t=9n*D,ts=(s-4n)*D-2n*t;if(ts<0n||ts*ts<16n*G*G*s||s*D*D<4n*G*G)throw Error("far tail");if((BigInt(M+1)*D/2n-2n*D-L)*D<2n*G*G)throw Error("r≥M+1");let piv=[],pen=[],pmin=null;for(let r=0;r<=M;r++){let a=9n*D+BigInt(r)*D/2n-L,rr=[];for(let n=64;n>=M+1-r;n--){a=BigInt(n+r)*D/2n-2n*D-L-ceil(G*G*BigInt(n+1),a);if(a<=0n)throw Error("pivot");if(pmin===null||a<pmin)pmin=a;rr.push(String(a))}piv.push(rr);pen.push(a)}
let arr=[],occ=[];function rec(n,a){if(a.length===N){let s=a.reduce((x,y)=>x+y);if(s){arr.push(a.reduce((s,v,i)=>s+v*32**i,0));occ.push(a)}return}for(let i=0;i<=n;i++)rec(n-i,[...a,i])}rec(M,[]);if(arr.length!==33648||q.length!==arr.length||q.some(x=>x<=0n))throw Error("shape");let ix=new Map(arr.map((x,i)=>[x,i])),bad=0,edge=0,min=null,up=0;for(let j=0;j<arr.length;j++){let a=occ[j],n=a.reduce((s,v)=>s+v,0),l=a.slice(1).concat(a[0]),r=[a.at(-1),...a.slice(0,-1)],u=ix.get(arr[j]+1),d=a[0]?ix.get(arr[j]-1):undefined,hl=ix.get(l.reduce((s,v,i)=>s+v*32**i,0)),hr=ix.get(r.reduce((s,v,i)=>s+v*32**i,0));let h=D*BigInt(n)*q[j]-2n*D*(q[hl]+q[hr])-2n*G*((u===undefined?0n:q[u])+BigInt(a[0])*(d===undefined?0n:q[d]));if(u!==undefined)up++;let row=h-2n*L*q[j];if(n===M){edge++;row=row*pen[n-a[0]]-2n*G*G*BigInt(a[0]+1)*q[j]}else row*=D;if(row<0n)bad++;if(min===null||row<min)min=row}return{N,M,L:String(L),dim:q.length,edge,up,bad,min:String(min),pmin:String(pmin),piv,pen:pen.map(String)}}


function run6(frozen=null){
const start=Date.now(),D=10n**12n,G=1148912529310n,L=-3040000000000n,N=6,M=18,scale=2**40;
const ceil=(a,b)=>{if(a<0n||b<=0n)throw Error('ceil');return(a+b-1n)/b};
let ts=(65n-4n)*D-18n*D;if(ts<0n||ts*ts<16n*G*G*65n||65n*D*D<4n*G*G)throw Error('far tail');if((19n*D/2n-2n*D-L)*D<2n*G*G)throw Error('other tail');
let piv=[],pen=[],pmin=null;for(let r=0;r<=M;r++){let a=9n*D+BigInt(r)*D/2n-L,rr=[];for(let n=64;n>=M+1-r;n--){a=BigInt(n+r)*D/2n-2n*D-L-ceil(G*G*BigInt(n+1),a);if(a<=0n)throw Error('nonpositive pivot');if(pmin===null||a<pmin)pmin=a;rr.push(String(a))}piv.push(rr);pen.push(a)}
const dim=134595,keys=new Uint32Array(dim),nn=new Uint8Array(dim),n0=new Uint8Array(dim),fac=new Float64Array(dim),w=new BigUint64Array(dim);let ix=new Map(),j=0,f=[1];for(let i=1;i<=18;i++)f.push(f.at(-1)*i);
function rec(rem,a,n,k,p){if(a===N){if(n){if(j>=dim||!Number.isSafeInteger(p)||!Number.isSafeInteger(f[18]/p))throw Error('shape or factorial');keys[j]=k;nn[j]=n;n0[j]=k&31;fac[j]=Math.sqrt(p);w[j]=BigInt(f[18]/p);ix.set(k,j++)}return}for(let i=0;i<=rem;i++)rec(rem-i,a+1,n+i,k+i*32**a,p*f[i])}rec(M,0,0,0,1);if(j!==dim||ix.size!==dim)throw Error('dim');
let ls=new Int32Array(dim),rs=new Int32Array(dim),us=new Int32Array(dim),ds=new Int32Array(dim),di=new Float64Array(dim),upc=new Float64Array(dim),dnc=new Float64Array(dim),edge=0,up=0;
for(let i=0;i<dim;i++){let k=keys[i],n=nn[i],a=n0[i];let l=(k>>>5)+(a<<25),r=((k&((1<<25)-1))<<5)+(k>>>25);ls[i]=ix.get(l);rs[i]=ix.get(r);us[i]=ix.get(k+1)??-1;ds[i]=a?(ix.get(k-1)??-1):-1;if(ls[i]===undefined||rs[i]===undefined)throw Error('rotation');
di[i]=n/2-Number(L)/1e12;upc[i]=1.14891252931*Math.sqrt(a+1);dnc[i]=1.14891252931*Math.sqrt(a);if(n===M){edge++;di[i]-=Number(G*G*BigInt(a+1))/Number(pen[n-a])/1e12}if(us[i]>=0)up++;if(!(di[i]>0))throw Error('diagonal')}
for(let i=0;i<dim;i++){if(rs[ls[i]]!==i||ls[rs[i]]!==i||us[i]>=0&&ds[us[i]]!==i||ds[i]>=0&&us[ds[i]]!==i)throw Error('adjoint graph')}
notify({dim,edge,up,pmin:String(pmin),seconds:(Date.now()-start)/1000});
function apply(v,o){for(let i=0;i<dim;i++)o[i]=di[i]*v[i]-v[ls[i]]-v[rs[i]]-(us[i]<0?0:upc[i]*v[us[i]])-(ds[i]<0?0:dnc[i]*v[ds[i]])}
function dot(a,b){let s=0;for(let i=0;i<dim;i++)s+=a[i]*b[i];return s}
let iter=0,res=null,negative=null,q;if(frozen!==null){if(frozen.length!==dim)throw Error('frozen shape');q=frozen.map(BigInt)}else{let x=new Float64Array(dim),r=new Float64Array(dim).fill(1),z=new Float64Array(dim),p=new Float64Array(dim),ap=new Float64Array(dim);for(let i=0;i<dim;i++)p[i]=z[i]=r[i]/di[i];let rho=dot(r,z);res=1;negative=false;
for(;iter<1000;iter++){if(Date.now()-start>650000)throw Error('time cap');apply(p,ap);let pp=dot(p,ap);if(!(pp>0)){negative=true;break}let a=rho/pp;for(let i=0;i<dim;i++){x[i]+=a*p[i];r[i]-=a*ap[i]}res=Math.sqrt(dot(r,r)/dim);if(res<1e-11){iter++;break}for(let i=0;i<dim;i++)z[i]=r[i]/di[i];let r2=dot(r,z),b=r2/rho;for(let i=0;i<dim;i++)p[i]=z[i]+b*p[i];rho=r2}
let proposal=negative?p:x;
q=Array.from(proposal,(v,i)=>{let y=v*fac[i]*scale;if(!Number.isFinite(y))throw Error('proposal overflow');return BigInt(Math.round(y))});}
let bad=0,nonpositive=0,min=null,sums=Array(19).fill(0n),inside=0n,norm=0n;
for(let i=0;i<dim;i++){if(q[i]<=0n)nonpositive++;let a=BigInt(n0[i]),n=nn[i],v=q[i],h=D*BigInt(n)*v-2n*D*(q[ls[i]]+q[rs[i]])-2n*G*((us[i]<0?0n:q[us[i]])+a*(ds[i]<0?0n:q[ds[i]])),row=h-2n*L*v;norm+=w[i]*v*v;inside+=w[i]*v*row;
if(n===M){let r=n-n0[i];sums[r]+=w[i]*2n*G*G*(a+1n)*v*v;row=row*pen[r]-2n*G*G*(a+1n)*v}else row*=D;
if(row<0n)bad++;if(min===null||row<min)min=row}
let den=pen.reduce((a,b)=>a*b,1n),num=inside*den;for(let r=0;r<19;r++)num-=sums[r]*(den/pen[r]);
return{N,M,L:String(L),dim,edge,up,pmin:String(pmin),piv,pen:pen.map(String),iter,res,negativeCG:negative,nonpositive,bad,min:String(min),norm:String(norm),quadNumerator:String(num),quadDenominator:String(den*2n*D*norm),q:q.map(String),seconds:(Date.now()-start)/1000}
}
function chunks(index,dir){let q=[];for(let x of index){let b=fs.readFileSync(path.join(dir,x.sha+'.json')),h=crypto.createHash('sha1').update('blob '+b.length+'\x00').update(b).digest('hex');if(h!==x.sha)throw Error('chunk SHA');let a=JSON.parse(b);if(a.length!==x.count||q.length!==x.start||a.some(v=>typeof v!=='string'||!/^[-]?[0-9]+$/.test(v)))throw Error('shape');q.push(...a)}return q}
let oldIndex=JSON.parse(fs.readFileSync(process.argv[2],'utf8')).filter(x=>x.name==='strong-Q5'),newIndex=JSON.parse(fs.readFileSync(process.argv[3],'utf8')),dir=process.argv[4],q5=chunks(oldIndex,dir).map(BigInt),q6=chunks(newIndex,dir),old=check5(q5),matched=check5(q5,-3040000000000n);
if(old.bad||matched.bad!==33648)throw Error('old controls');let a=run6(process.argv.includes('--proposal')?null:q6),{q,...r}=a;
if(process.argv.includes('--proposal')&&q.some((v,i)=>v!==q6[i]))throw Error('proposal mismatch');if(BigInt(r.quadNumerator)>=0n)throw Error('negative certificate');
console.log(JSON.stringify({old,matched,Q6:r},null,2));
