const fs=require('node:fs'),assert=require('node:assert/strict'),crypto=require('node:crypto'),path=require('node:path');function read(p,s){let b=fs.readFileSync(path.join(__dirname,p));assert.equal(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex'),s,p);return JSON.parse(b)}
function foldCF(qs,g,L){const D=10n**12n,b=23,M=18,N=5,last=b**4,all=[],ceil=(a,b)=>{if(a<0n||b<=0n)throw Error('ceil');let k=a/b;if(k*b!==a)k++;if(k*b<a||(k-1n)*b>=a)throw Error('directed');return k};
const s=65n,t=9n*D,x=(s-4n)*D-2n*t;if(x<0n||x*x<16n*g*g*s||s*D*D<4n*g*g)throw Error('tail');if((BigInt(M+1)*D/2n-2n*D-L)*D<=2n*g*g)throw Error('large rest');
let piv=[],pen=[],pmin=null;for(let r=0;r<=M;r++){let p=(9n*D+BigInt(r)*D/2n-L),rr=[];for(let n=64;n>=M+1-r;n--){p=BigInt(n+r)*D/2n-2n*D-L-ceil(g*g*BigInt(n+1),p);if(p<=0n)throw Error('pivot');rr.push(String(p));if(pmin===null||p<pmin)pmin=p}piv.push(rr);pen.push(p)}
for(let a=0;a<=M;a++)for(let c=0;c<=M-a;c++)for(let d=0;d<=M-a-c;d++)for(let e=0;e<=M-a-c-d;e++)for(let f=0;f<=M-a-c-d-e;f++)if(a+c+d+e+f)all.push([a+b*c+b*b*d+b**3*e+last*f,a+c+d+e+f]);
if(all.length!==qs.length)throw Error('shape');const q=new Map(all.map(([x],i)=>[x,BigInt(qs[i])]));if([...q.values()].some(x=>x<=0n))throw Error('positive');let min=null,bad=0,edge=0,up=0;const get=x=>q.get(x)??0n;
for(const [x,n]of all){let n0=x%b,l=Math.floor(x/b)+n0*last,r=(x*b)%(b*last)+Math.floor(x/last),v=get(x);if(!q.has(l)||!q.has(r))throw Error('rot');let h=D*BigInt(n)*v-2n*D*(get(l)+get(r))-2n*g*(get(x+1)+BigInt(n0)*get(x-1)),z=h-2n*L*v;if(n===M){edge++;z=z*pen[n-n0]-2n*g*g*BigInt(n0+1)*v}else {up++;if(!q.has(x+1))throw Error('up');z*=D};if(z<0n)bad++;if(min===null||z<min)min=z;}
return{N,M,L:String(L),dim:q.size,edge,up,bad,min:String(min),pmin:String(pmin),piv,pen:pen.map(String)}}

const D=10n**12n,S=2n*D;
function moment(qs,G,poles,g) {
 const base=21n,N=30,last=base**BigInt(N-1),whole=last*base;
 const L=x=>x/base+(x%base)*last,R=x=>x*base%whole+x/last;
 const n0=x=>x%base,nbr=x=>[L(x),R(x),x+1n,...(n0(x)?[x-1n]:[])];
 let front=[0n],all=[0n],seen=new Set(all),levels=[1];
 for(let g=1;g<=G;g++){let next=[];for(const x of front)for(const y of nbr(x))if(!seen.has(y)){seen.add(y);next.push(y)}for(const y of next)all.push(y);front=next;levels.push(all.length)}
 if(qs.length!==all.length)throw Error('shape');
 const q=new Map(all.map((x,i)=>[x,BigInt(qs[i])]));if([...q.values()].some(x=>x<=0n))throw Error('positive');
 const outside=new Set();for(const x of all)for(const y of nbr(x))if(!seen.has(y))outside.add(y);
 const fac=[1n];for(let i=1;i<=G+1;i++)fac.push(fac.at(-1)*BigInt(i));
 const get=x=>q.get(x)??0n;let Z=0n,H=0n,R2=0n,leak=0n;
 function row(x,inward){let y=x,n=0,f=1n;while(y){let z=Number(y%base);n+=z;f*=fac[z];y/=base}if(n>G+1||fac[G+1]%f)throw Error('weight');const w=fac[G+1]/f,v=get(x),h=D*BigInt(n)*v-S*(get(L(x))+get(R(x)))-2n*g*(get(x+1n)+(n0(x)?n0(x)*get(x-1n):0n));R2+=w*h*h;if(inward){Z+=w*v*v;H+=w*v*h}else leak+=w*h*h}
 for(const x of all)row(x,true);for(const x of outside)row(x,false);
 const VN=R2*Z-H*H,VD=S*S*Z*Z;if(VN<0n)throw Error('variance');
 const floor=(x,y)=>x>=0n?x/y:-((-x+y-1n)/y),ceil=(x,y)=>-floor(-x,y);
 return poles.map(p=>{const pn=p*S*Z-D*H;if(pn<=0n)throw Error('mean not below pole');const Tn=p*S*H-D*R2,Td=S*pn,lo=floor(Tn*D,Td),hi=ceil(H*D,S*Z);return{levels,leakN:outside.size,Z:String(Z),H:String(H),R:String(R2),leak:String(leak),VN:String(VN),VD:String(VD),Tn:String(Tn),Td:String(Td),L:String(lo),U:String(hi),variance24:String(ceil(VN*10n**24n,VD)),E24:String(ceil(H*10n**24n,S*Z)),width12:String(hi-lo)}})
}
const m=read('author/manifest.json','31b38987732cb879fdc236cddf5f83f5c5bf2f36'),idx=read('author/index.txt',m.refs.index),expectedF=read('author/fold_rows.txt',m.refs.fold_rows),expectedM=read('author/moment_rows.txt',m.refs.moment_rows),controls=read('author/controls.txt',m.refs.controls),groups={};assert.equal(idx.length,88);for(let r of idx){let xs=read('witness/'+r.sha+'.json',r.sha);assert.equal(xs.length,r.count);assert(xs.every(x=>typeof x==='string'&&/^[1-9][0-9]*$/.test(x)));let a=groups[r.name]??=[];assert.equal(a.length,r.start);for(let x of xs)a.push(x)}assert.equal(Object.values(groups).reduce((s,x)=>s+x.length,0),516987);
const fold={},moments=[];for(let [i,k,G,L,badL,gen]of [[0,'strong',1148912529310n,-3090000000000n,-3000000000000n,17],[1,'moderate',812403840464n,-2250000000000n,-2100000000000n,15]]){let r=foldCF(groups[k+'-Q5'],G,L),bad=foldCF(groups[k+'-Q5'],G,badL),negative={L:bad.L,bad:bad.bad,min:bad.min};assert.deepStrictEqual(r,expectedF[i]);assert.deepStrictEqual(negative,Object.fromEntries(Object.entries(controls.negative[i]).filter(([k])=>k!=='name')));fold[k]={r,negative};let t=moment(groups[k+'-gen'+gen],gen,[L],G)[0];assert.deepStrictEqual(t,expectedM[i]);moments.push(t)}assert.deepStrictEqual({fold,moments},JSON.parse(fs.readFileSync(path.join(__dirname,'peer-results.json'),'utf8')));console.log(JSON.stringify({fold,moments},null,2));