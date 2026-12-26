function run(q){
const need=(x,m)=>{if(!x)throw Error(m)},D=10n**12n,G=1414213562370n,l=-2600000000000n,t=4600000000000n;
function fold(q0){
let q=q0.map(BigInt),rows=[],ix=new Map,enc=a=>a[0]+19*a[1]+361*a[2]+6859*a[3];
for(let a=0;a<=18;a++)for(let b=0;b<=18-a;b++)for(let c=0;c<=18-a-b;c++)for(let d=0;d<=18-a-b-c;d++)if(a+b+c+d){let v=[a,b,c,d];ix.set(enc(v),rows.length);rows.push(v)}
need(rows.length===7314&&q.length===7314&&q.every(x=>x>0n),"shape");
let delta=19n*D-2n*D-t;
need(delta>=0n&&delta*delta>=4n*G*G*19n&&19n*D*D>=G*G,"tail");
let min=null,bad=0,swapBad=0,edge=0,up=0;let get=a=>q[ix.get(enc(a))]||0n;
for(let j=0;j<rows.length;j++){
let a=rows[j],n=a.reduce((x,y)=>x+y,0),[i,b,c,d]=a,v=q[j],left=get([b,c,d,i]),right=get([d,i,b,c]);need(left>0n&&right>0n,"rot");
let plus=n<18?get([i+1,b,c,d]):0n,minus=i>0&&n>1?get([i-1,b,c,d]):0n;
if(n<18){need(plus>0n,"up");up++}if(i>0&&n>1)need(minus>0n,"down");if(n===18)edge++;
let h=D*(BigInt(n)*v-left-right)-G*(plus+BigInt(i)*minus);
let reserve=n===18?G*G*BigInt(i+1)*v:0n;
let row=(h-l*v)*(t-l)-reserve;
if(min===null||row<min)min=row;
if(row<0n)bad++;
let lh=-2300000000000n;if((h-lh*v)*(t-lh)-reserve<0n)swapBad++;
}
return {N:4,M:18,dim:rows.length,edge,up,bad,min:String(min),swapBad,L:String(l),tau:String(t)}
}
function moment(q0,N){
let q=q0.map(BigInt);need(q.every(x=>x>0n),"positive");
let shift=4n*BigInt(N-1),mask=(1n<<BigInt(4*N))-1n,left=x=>(x>>4n)|((x&15n)<<shift),right=x=>((x<<4n)&mask)|(x>>shift);
let arr=[0n],ix=new Map([[0n,0]]),levels=[1],first=0;let ops=x=>[left(x),right(x),x+1n,...((x&15n)>0n?[x-1n]:[])];
for(let g=1;g<=14;g++){let end=arr.length;for(let j=first;j<end;j++)for(let y of ops(arr[j]))if(!ix.has(y)){ix.set(y,arr.length);arr.push(y)}first=end;levels.push(arr.length)}
need(q.length===arr.length,"shape "+N);
let ext=new Set;for(let x of arr)for(let y of ops(x))if(!ix.has(y))ext.add(y);
let fac=[1n];for(let i=1;i<=15;i++)fac.push(fac.at(-1)*BigInt(i));
function weights(x){let n=0,w=1n,z=x;while(z){let k=Number(z&15n);n+=k;w*=fac[k];z>>=4n}need(n<=15&&fac[15]%w===0n,"factor");return [BigInt(n),fac[15]/w]}
let get=x=>q[ix.get(x)]||0n,Z=0n,H=0n,R=0n,leak=0n;
function pull(x,n){let k=x&15n;return D*(n*get(x)-get(left(x))-get(right(x)))-G*((k?k*get(x-1n):0n)+(k<15n?get(x+1n):0n))}
for(let x of arr){let [n,w]=weights(x),v=get(x),hx=pull(x,n);Z+=w*v*v;H+=w*v*hx;R+=w*hx*hx;}
for(let x of ext){let [n,w]=weights(x),hx=pull(x,n);let term=w*hx*hx;R+=term;leak+=term;}
let VN=R*Z-H*H,VD=D*D*Z*Z;need(VN>=0n,"variance");
let Tn0=l*H-R,Td0=D*(l*Z-H);
need(Td0>0n,"pole order");
let Tn=Tn0*D,Td=Td0*D; // author scales both by D
let floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b),lo=floor(Tn0*D,Td0),hi=ceil(H,Z),out={N,levels,leakN:ext.size,Z:String(Z),H:String(H),R:String(R),leak:String(leak),VN:String(VN),VD:String(VD),Tn:String(Tn),Td:String(Td),L:String(lo),U:String(hi),variance24:String(ceil(VN*10n**24n,VD)),E24:String(ceil(H*10n**24n,D*Z)),width12:String(hi-lo)};
let optimistic=R-leak;out.omittedExteriorL=String(floor((l*H-optimistic)*D,Td0));return out;
}
return {fold:fold(q.Q4),moment:[moment(q.P16g14,16),moment(q.P32g14,32)]};
}
if(typeof module!=="undefined"&&require.main===module){const fs=require("node:fs");const q=Object.fromEntries(["Q4","P16g14","P32g14"].map((k,i)=>[k,JSON.parse(fs.readFileSync(process.argv[i+2],"utf8"))]));console.log(JSON.stringify(run(q),null,2));}
