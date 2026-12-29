function sha1(s){const n=s.length,sz=Math.ceil((n+9)/64)*64,b=new Uint8Array(sz);for(let i=0;i<n;i++){let a=s.charCodeAt(i);if(a>127)throw Error('ASCII');b[i]=a}b[n]=128;let dv=new DataView(b.buffer);dv.setUint32(sz-4,n*8,false);let h=[0x67452301,0xefcdab89,0x98badcfe,0x10325476,0xc3d2e1f0],w=new Int32Array(80),rot=(x,n)=>(x<<n)|(x>>>(32-n));for(let o=0;o<sz;o+=64){for(let j=0;j<16;j++)w[j]=dv.getInt32(o+4*j,false);for(let j=16;j<80;j++)w[j]=rot(w[j-3]^w[j-8]^w[j-14]^w[j-16],1);let[a,c,d,e,f]=h;for(let j=0;j<80;j++){let k=j<20?0x5a827999:j<40?0x6ed9eba1:j<60?0x8f1bbcdc:0xca62c1d6,fn=j<20?(c&d)|(~c&e):j<40?c^d^e:j<60?(c&d)|(c&e)|(d&e):c^d^e;let t=(rot(a,5)+fn+f+k+w[j])|0;f=e;e=d;d=rot(c,30);c=a;a=t}for(let [i,v] of [a,c,d,e,f].entries())h[i]=(h[i]+v)|0}return h.map(x=>(x>>>0).toString(16).padStart(8,'0')).join('')}
function replay(qs,N,L){
const D=10n**12n,G=1148912529310n,M=18,oldL=BigInt(L),s=65n,T=9n*D;
let tt=(s-4n)*D-2n*T;if(tt<=0n||tt*tt<=16n*G*G*s||s*D*D<=4n*G*G)throw Error('tail');
if((19n*D/2n-2n*D-oldL)*D<=2n*G*G)throw Error('r≥19');
let piv=[],pen=[],pmin=null;
for(let r=0;r<=M;r++){let a=9n*D+BigInt(r)*D/2n-oldL,rr=[];for(let n=64;n>=19-r;n--){let diag=BigInt(n+r)*D/2n-2n*D-oldL,z=diag*a-G*G*BigInt(n+1);if(z<=0n)throw Error('pivot sign');a=z/a;if(a<=0n)throw Error('pivot');rr.push(String(a));if(pmin===null||a<pmin)pmin=a}piv.push(rr);pen.push(a)}
// Bounded lexicographic odometer with last digit fastest, without recursive composition enumeration.
let p=Array(N).fill(0),rad=Array.from({length:N},(_,i)=>19**i),arr=[],ix=new Map,occ=[],nrank=[];
function enc(a){return a.reduce((s,v,i)=>s+v*rad[i],0)}
while(true){let n=p.reduce((a,b)=>a+b,0);if(n){let k=enc(p);if(ix.has(k))throw Error('key');ix.set(k,arr.length);arr.push(k);occ.push(p.slice());nrank.push(n)}
let k=N-1;while(k>=0){let sum=p.slice(0,k+1).reduce((a,b)=>a+b,0);if(sum<M){p[k]++;for(let j=k+1;j<N;j++)p[j]=0;break}k--}if(k<0)break}
if(arr.length!==qs.length||arr.length!==(N===5?33648:134595))throw Error('shape');
let q=qs.map(BigInt),h=Array(q.length).fill(0n),f=[1n];for(let i=1;i<=18;i++)f.push(f[i-1]*BigInt(i));let edge=0,up=0;
function need(k){let a=ix.get(k);if(a===undefined)throw Error('rotation');return a}
for(let j=0;j<arr.length;j++){let a=occ[j],n=nrank[j],o=a[0],v=q[j];h[j]+=D*BigInt(n)*v;let l=enc([...a.slice(1),a[0]]),r=enc([a.at(-1),...a.slice(0,-1)]);h[need(l)]-=2n*D*v;h[need(r)]-=2n*D*v;
if(n<M){let u=ix.get(arr[j]+1);if(u===undefined)throw Error('up');h[u]-=2n*G*BigInt(o+1)*v;up++}else edge++;
if(o>0&&n>1){let d=ix.get(arr[j]-1);if(d===undefined)throw Error('down');h[d]-=2n*G*v}}
let bad=0,min=null,nonpositive=0,Z=0n,inside=0n,sums=Array(19).fill(0n);
for(let j=0;j<arr.length;j++){let a=occ[j],n=nrank[j],o=a[0],v=q[j],p=a.reduce((p,x)=>p*f[x],1n);if(f[18]%p)throw Error('factorial');let w=f[18]/p;
if(v<=0n)nonpositive++;let row=h[j]-2n*oldL*v;Z+=w*v*v;inside+=w*v*row;
if(n===M){let r=n-o;let x=2n*G*G*BigInt(o+1);sums[r]+=w*x*v*v;row=row*pen[r]-x*v}else row*=D;
if(row<0n)bad++;if(min===null||row<min)min=row}
let den=pen.reduce((a,b)=>a*b,1n),num=inside*den;for(let r=0;r<19;r++)num-=sums[r]*(den/pen[r]);
return {N,M,L:String(oldL),dim:q.length,edge,up,bad,min:String(min),pmin:String(pmin),piv,pen:pen.map(String),nonpositive,norm:String(Z),quadNumerator:String(num),quadDenominator:String(den*2n*D*Z),inside:String(inside),sums:sums.map(String)}
}
const fs=require('fs'),path=require('path');
function chunks(index,dir){let q=[];for(let x of index){let s=fs.readFileSync(path.join(dir,x.sha+'.json'),'utf8');if(sha1('blob '+s.length+'\0'+s)!==x.sha)throw Error('SHA');let a=JSON.parse(s);if(a.length!==x.count||q.length!==x.start||a.some(v=>typeof v!=='string'||!(/^-?\d+$/).test(v)))throw Error('shape');q.push(...a)}return q}
let old=chunks(JSON.parse(fs.readFileSync(process.argv[2],'utf8')).filter(x=>x.name==='strong-Q5'),process.argv[4]),q=chunks(JSON.parse(fs.readFileSync(process.argv[3],'utf8')),process.argv[4]);let r={old:replay(old,5,-3090000000000n),matched:replay(old,5,-3040000000000n),Q6:replay(q,6,-3040000000000n)};
let n=BigInt(r.Q6.quadNumerator),d=BigInt(r.Q6.quadDenominator),x=n*10n**12n;if(x>=0n)throw Error('negative');r.negativeRay12=[String(-((-x+d-1n)/d)),String(-(-x/d))];console.log(JSON.stringify(r,null,2))
