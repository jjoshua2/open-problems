function remainder(q,z){
const U=4000n,S=10n**12n,LC=25600n,root=n=>{if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2)),y;while((y=(x+n/x)>>1n)<x)x=y;return x},ce=(n,d)=>n>=0n?(n+d-1n)/d:n/d,min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;
q=q.map(BigInt);let mass=Array(160).fill(0n),N=0n;
for(let i=0;i<z.cells.length;i++){let x=BigInt(z.cells[i].i0),y=BigInt(z.cells[i].i1),h=y-x,a=q[i],b=q[i+1],d=b-a;N+=h*(a*a+a*b+b*b);
for(let p=x;p<y;){let k=Number(p/1000n),e=min(y,BigInt(k+1)*1000n),u=p-x,v=e-x,raw=3n*a*a*h*h*(v-u)+3n*a*d*h*(v*v-u*u)+d*d*(v*v*v-u*u*u);if(raw<0n||LC%(h*h))throw Error("mass");mass[k]+=raw*(LC/(h*h));p=e}}
let total=mass.reduce((a,b)=>a+b,0n);if(total!==N*LC)throw Error("norm");let caps=[S/10n,S/5n,2n*S/5n],A=[0n,0n,0n],R=[0n,0n,0n],f=mass.map((_,i)=>ce(max(-24n,24n-BigInt(i))*S,144n)),cnt=0;
for(let i=0;i<160;i++)for(let j=i;j<160;j++){let mi=BigInt(i),mj=BigInt(j),r=mi+1n,s=mj+1n,w=mass[i]*mass[j]*BigInt(i===j?1:2);let radial=max(0n,4n*S/(r+s)-f[i]-f[j]);for(let k=0;k<3;k++)R[k]+=w*min(caps[k],radial)*16n;
for(let m=-8;m<8;m++){let c=BigInt(m),num=8n*(r*r+s*s)-2n*c*(m<0?r*s:mi*mj),Q=10n**8n,d2=ce(num*Q*Q,128n),d=root(d2);if(d*d<d2)d++;if(d<=0n)throw Error("dist");let x=max(0n,S*Q/d-f[i]-f[j]);for(let k=0;k<3;k++)A[k]+=w*min(caps[k],x);cnt++}}
let den=16n*total*total;return JSON.parse(JSON.stringify({N,total,mass,cnt,caps,A,R,den,angular:A.map(x=>x/den),radial:R.map(x=>x/den)},(k,v)=>typeof v==="bigint"?String(v):v))
}return remainder;