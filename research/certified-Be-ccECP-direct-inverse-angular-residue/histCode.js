function histogram(rem){
const S=10n**12n,Q=10n**8n,root=n=>{if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2)),y;while((y=(x+n/x)>>1n)<x)x=y;return x},ce=(n,d)=>n>=0n?(n+d-1n)/d:n/d,max=(a,b)=>a>b?a:b,step=10n**9n, mass=rem.mass.map(BigInt),f=mass.map((_,i)=>ce(max(-24n,24n-BigInt(i))*S,144n)),ang=new Map,rad=new Map;
const add=(m,k,w)=>m.set(k,(m.get(k)||0n)+w);let cnt=0;
for(let i=0;i<160;i++)for(let j=i;j<160;j++){let mi=BigInt(i),mj=BigInt(j),r=mi+1n,s=mj+1n,w=mass[i]*mass[j]*BigInt(i===j?1:2),radial=max(0n,4n*S/(r+s)-f[i]-f[j]);add(rad,radial/step,w*16n);
for(let m=-8;m<8;m++){let c=BigInt(m),num=8n*(r*r+s*s)-2n*c*(m<0?r*s:mi*mj),d2=ce(num*Q*Q,128n),d=root(d2);if(d*d<d2)d++;if(d<=0n)throw Error("dist");let x=max(0n,S*Q/d-f[i]-f[j]);add(ang,x/step,w);cnt++}}
let total=BigInt(rem.den);for(let x of [ang,rad])if([...x.values()].reduce((s,w)=>s+w,0n)!==total)throw Error("norm");
return JSON.parse(JSON.stringify({cnt,total,step,angular:[...ang].sort((x,y)=>x[0]<y[0]?-1:x[0]>y[0]?1:0),radial:[...rad].sort((x,y)=>x[0]<y[0]?-1:x[0]>y[0]?1:0)},(k,v)=>typeof v==="bigint"?String(v):v))}
return histogram;