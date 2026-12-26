const text=x=>console.log(JSON.stringify(x));
function exact4(){
const nx=4,ny=3,V=10,mu=1,wx=[[3,6,3],[6,12,6],[3,6,3]],wy=[[4,4],[8,8],[8,8],[4,4]],n=12,D=4500,edges=[];for(let x=0;x<nx;x++)for(let y=0;y<ny;y++){let i=x*ny+y;if(x<nx-1)edges.push([i,i+ny,wx[x][y]]);if(y<ny-1)edges.push([i,i+1,wy[x][y]])}let S=wx.flat().reduce((a,b)=>a+b,0);if(S!==48||S!==wy.flat().reduce((a,b)=>a+b,0))throw Error("weights");
let groups=Array.from({length:n+1},()=>[]),bits=x=>{let n=0;while(x){x&=x-1;n++}return n};for(let x=0;x<1<<n;x++)groups[bits(x)].push(x);
let out=[],sc=2**20,sq=BigInt(sc)**2n;
for(let p=0;p<=n;p++){let g=groups[p],idx=new Map(g.map((x,i)=>[x,i])),d=g.length,A=Array.from({length:d},()=>new Int32Array(d));for(let i=0;i<d;i++){let x=g[i];A[i][i]=5104*S;for(let [u,v,w]of edges){let a=(x>>u)&1,b=(x>>v)&1;A[i][i]+=w*(D*V*a*b-D*(a+b)/2);if(a!==b){let mask=((1<<v)-(1<<(u+1)));let sign=bits(x&mask)%2?-1:1;A[idx.get(x^(1<<u)^(1<<v))][i]-=sign*w*D}}}
let C=Array.from({length:d},()=>new Float64Array(d));
for(let i=0;i<d;i++){let ci=C[i],ai=A[i];for(let j=0;j<=i;j++){let cj=C[j],z=ai[j]/D-(i===j?.005:0);for(let k=0;k<j;k++)z-=ci[k]*cj[k];if(i===j){if(!(z>0))throw Error("proposal "+p+" "+i+" "+z);ci[j]=Math.sqrt(z)}else ci[j]=z/cj[j]}}
let R=C.map((r,i)=>Float64Array.from(r.slice(0,i+1),x=>Math.round(x*sc))),norm=0n;
for(let r of R){let z=0n;for(let a of r){if(!Number.isSafeInteger(a))throw Error("int");z+=BigInt(a)**2n}if(z>norm)norm=z}
if(norm>=2n**53n)throw Error("overflow "+norm);
let marg=Array(d).fill(0n);for(let i=0;i<d;i++){let ri=R[i],ai=A[i];for(let j=0;j<=i;j++){let rj=R[j],dot=0;for(let k=0;k<=j;k++)dot+=ri[k]*rj[k];if(!Number.isSafeInteger(dot)||ai[j]!==A[j][i])throw Error("sym/int");let e=BigInt(ai[j])*sq-BigInt(D)*BigInt(dot);if(i===j)marg[i]+=e;else{let w=e<0n?-e:e;marg[i]-=w;marg[j]-=w}}}
let mm=marg.reduce((a,b)=>a<b?a:b);if(mm<=0n)throw Error("not PSD "+p+" "+mm);let row={p,d,margin:mm.toString(),norm:norm.toString()};out.push(row);text(row)}
return out
}
exact4();
