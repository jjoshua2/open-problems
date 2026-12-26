function alt(input,expected,source){
const assert=(x,m)=>{if(!x)throw Error(m)},S=1000000n,mod=(x,n)=>(x%n+n)%n;let patches=[];
for(let c of [...input.certs,{m:9,j:0,l:1000,rounded:-417865,geom:true,cert:input.geometry}]){
let {m,j,l,rounded}=c,words=[];for(let x=(1<<m)-1;x>=0;x--)if(x.toString(2).replace(/0/g,'').length===(m+1)/2)words.push(x);
let n=words.length,scale=BigInt(10*(m-1)*(m-2)*1000),ix=new Map(words.map((w,i)=>[w,i]));
for(let s of [-1,1]){
let M=Array.from({length:n},(_,i)=>Array.from({length:n},(_,k)=>i===k?-4n*scale*BigInt(rounded):0n));
for(let a=0;a<m;a++)for(let b=a+1;b<m;b++){let w=b-a===1?10*(m-2)*(s*l*(-1)**a+(c.geom?0:1000)):b-a===2?j*(m-1)*1000:0;if(!w)continue;let W=BigInt(w)*S;
for(let k=0;k<n;k++){let x=words[k],y=x^((1<<a)|(1<<b));if(((x>>a)&1)===((x>>b)&1))M[k][k]+=W;else{M[k][k]-=W;M[ix.get(y)][k]+=2n*W}}}
let prev=1n;for(let i=0;i<n;i++){let p=M[i][i];assert(p>0n,'positive');for(let k=i+1;k<n;k++)for(let t=i+1;t<=k;t++){let z=p*M[k][t]-M[k][i]*M[i][t];assert(z%prev===0n,'division');M[k][t]=M[t][k]=z/prev}prev=p}
assert(String(prev)===c.cert.last,'det');patches.push({m,j,l,s,n});}
}
let coverage=[];for(let m of [3,9]){let counts=new Map();for(let i=0;i<100;i++)for(let d of [1,2])for(let a=0;a<m-d;a++){let u=(i+a)%100,v=(i+a+d)%100,key=d+':'+u+':'+v,r=counts.get(key)||[0,0];r[0]++;r[1]+=d===1?(-1)**(i+a):0;counts.set(key,r)}assert(counts.size===200,'bond');for(let [key,[n,sg]] of counts){let [d,u]=key.split(':').map(Number);assert(n===m-d&&sg===(d===1?n*(-1)**u:0),'cover')}coverage.push([m,counts.size]);}
const pop=x=>{let p=0;while(x){x&=x-1n;p++}return p},bit=x=>1n<<BigInt(x);
function pw(a,b,t){let z=bit(a)|bit(b);return [t===2?0n:z,t===0?0n:z,t===1?2:0]} // X,Y,Z represented i^p X^x Z^z
function prod(a,b){return [a[0]^b[0],a[1]^b[1],mod(a[2]+b[2]+2*pop(a[1]&b[0]),4)]}
function anti(a,b){return (pop(a[1]&b[0])+pop(b[1]&a[0]))%2}
const key=a=>a[0]+','+a[1];
let D=[],H=[];for(let a=0;a<100;a++)for(let t=0;t<3;t++){D.push([pw(a,(a+1)%100,t),(-1)**a]);H.push([pw(a,(a+1)%100,t),10,0]);H.push([pw(a,(a+2)%100,t),1,1]);}
let C=new Map();for(let [h,c,v] of H)for(let [d,w] of D)if(anti(h,d)){let hd=prod(h,d);for(let [e,f] of D)if(anti(e,hd)){let r=prod(e,hd);assert(r[2]%2===0,'imag phase');let k=key(r),z=C.get(k)||[0,0];z[v]+=4*c*w*f*(r[2]===0?1:-1);C.set(k,z);}}
let comm=[];for(let j=1;j<=6;j++){let vals=[...C.values()].map(([a,b])=>a+j*b),r={N:100,j,abs:vals.reduce((a,b)=>a+Math.abs(b),0),nonzero:vals.filter(Boolean).length,den:640000000};assert(JSON.stringify(r)===JSON.stringify(expected.comm[j-1]),'comm');comm.push(r)}
let srcrows=source.lines;assert(srcrows.length===5,'u count');for(let r of input.rows){let line=srcrows.find(x=>x.startsWith('| J1J2/chain_100_P_0.'+r.j+' |')),p=line.match(/\| (-?\d+)\/(\d+) \(outward (-?\d+)\/10\^12\)/);assert(BigInt(p[3])===BigInt(r.siteUpper),'u');assert(BigInt(p[3])*BigInt(p[2])>=BigInt(p[1])*10n**12n&&(BigInt(p[3])-1n)*BigInt(p[2])<BigInt(p[1])*10n**12n,'ceil');}
return {patches,coverage,comm};
}