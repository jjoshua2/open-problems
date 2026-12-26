const fs=require('node:fs'),assert=require('node:assert/strict'),crypto=require('node:crypto'),path=require('node:path');function get(p,s){let b=fs.readFileSync(path.join(__dirname,p));assert.equal(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex'),s,p);return JSON.parse(b)}
const D=10n**12n,g=994987437107n,S=2n*D;
function fold(qs,L=-2620000000000n){
 const b=25, r=b**4,M=22,t=-D/10n,gap=t-L,rows=[];
 for(let a=0;a<=M;a++)for(let c=0;c<=M-a;c++)for(let d=0;d<=M-a-c;d++)for(let e=0;e<=M-a-c-d;e++)for(let f=0;f<=M-a-c-d-e;f++)if(a+c+d+e+f)rows.push([a+b*c+b*b*d+b**3*e+r*f,a+c+d+e+f]);
 if(rows.length!==qs.length||gap<=0n)throw Error('shape/gap');
 const q=new Map(rows.map(([x],i)=>[x,BigInt(qs[i])]));
 if([...q.values()].some(x=>x<=0n))throw Error('positive');
 const tail=23n,lhs=(tail-4n)*D-2n*t;if(lhs<0n||lhs*lhs<16n*g*g*tail||tail*D*D<4n*g*g)throw Error('tail');
 let min=null,bad=0,edge=0,up=0,swapBad=0;
 const get=x=>q.get(x)??0n;
 for(const [x,n] of rows){const v=get(x),l=Math.floor(x/b)+(x%b)*r,rr=(x*b)%(b*r)+Math.floor(x/r),n0=BigInt(x%b);if(!q.has(l)||!q.has(rr))throw Error('rotation');const h=D*BigInt(n)*v-S*(get(l)+get(rr))-2n*g*(get(x+1)+n0*get(x-1));
 const cross=n===M?2n*g*g*(n0+1n)*v:0n;if(n===M)edge++;else{if(!q.has(x+1))throw Error('up');up++}
 const det=(h-2n*L*v)*gap-cross;if(min===null||det<min)min=det;if(det<0n)bad++;
 const target=-2500000000000n;if((h-2n*target*v)*(t-target)-cross<0n)swapBad++;
 }
 return {N:5,M,dim:q.size,edge,up,bad,min:String(min),swapBad,L:String(L),tau:String(t)};
}
function moment(qs,G,poles) {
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
const manifest=get('author/manifest.json','f5eb1b70ca11f1722f9e13889fca91c29bf36497'),index=get('author/index.txt',manifest.refs.index),prior=get('author/gen15index.json',manifest.priorGen15Index);assert.equal(index.length,75);assert.equal(prior.parts.length,15);const groups={};for(const r of [...index,...prior.parts.map(x=>({...x,name:'gen15P30'}))]){const xs=get('witness/'+r.sha+'.json',r.sha);assert.equal(xs.length,r.count);assert(xs.every(x=>typeof x==='string'&&/^[1-9][0-9]*$/.test(x)));const a=groups[r.name]??=[];assert.equal(a.length,r.start);for(const x of xs)a.push(x)}assert.equal(groups.foldP5.length+groups.gen17P30.length,442368);assert.equal(groups.gen15P30.length,88052);const f=fold(groups.foldP5),t=[...moment(groups.gen15P30,15,[-2700000000000n,-2620000000000n]),...moment(groups.gen17P30,17,[-2620000000000n])];assert.deepStrictEqual(f,get('author/fold_rows.txt',manifest.refs.fold_rows));assert.deepStrictEqual(t,get('author/temple_rows.txt',manifest.refs.temple_rows));assert.deepStrictEqual({fold:f,moments:t},JSON.parse(fs.readFileSync(path.join(__dirname,'peer-results.json'),'utf8')));console.log(JSON.stringify({fold:f,moments:t},null,2));
