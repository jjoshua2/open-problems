function exact(s,L,U5=84n){
let {w,h,cap}=s,n=w*h,b=cap+1,M=L*L/n,K=L*L,p=Array.from({length:n},(_,i)=>b**i),D=b**n;
if(L%w||L%h||M<2)throw Error("tile");
let q=new Map;for(let [m,a]of s.q){if(!Number.isSafeInteger(m)||m<0||m>=D||!Number.isSafeInteger(a)||a<=0||q.has(m))throw Error("q");q.set(m,BigInt(a))}
let N=Array(cap*n+1).fill(0n),H=N.slice(),B=Array.from({length:n},()=>N.slice()),fac=[1n,1n,2n,6n],scale=fac[cap]**BigInt(n);
let bonds=[];for(let y=0;y<h;y++)for(let x=0;x<w;x++){let i=x+w*y;if(x+1<w)bonds.push([i,i+1]);if(y+1<h)bonds.push([i,i+w]);}
let transitions=0,localB=0;
for(let [m,v]of q){let a=p.map(t=>Math.floor(m/t)%b),r=a.reduce((s,t)=>s+t,0),wt=scale/a.reduce((v,x)=>v*fac[x],1n),z=v*v*wt;
N[r]+=z;H[r]+=U5*BigInt(a.reduce((s,t)=>s+t*(t-1)/2,0))*z;
for(let [i,j]of bonds)for(let [f,t]of [[i,j],[j,i]])if(a[f]>0&&a[t]<cap){let u=q.get(m-p[f]+p[t]);if(u){H[r]-=5n*v*u*BigInt(a[f])*wt;transitions++;}}
for(let i=0;i<n;i++)if(a[i]<cap){let u=q.get(m+p[i]);if(u){B[i][r]+=v*u*wt;localB++;}}
}
let conv=(a,b)=>{let c=Array(Math.min(K+1,a.length+b.length-1)).fill(0n);for(let i=0;i<a.length;i++)if(a[i])for(let j=0;j<b.length&&i+j<c.length;j++)if(b[j])c[i+j]+=a[i]*b[j];return c};
let pow=[[1n]];for(let i=1;i<=M;i++)pow.push(conv(pow[i-1],N));
let norm=pow[M][K];if(norm<=0n)throw Error("norm");let local=BigInt(M)*conv(pow[M-1],H)[K],seam=0n;
let tileOf=(x,y)=>[Math.floor(x/w)+(L/w)*Math.floor(y/h),x%w+w*(y%h)],edge=new Set,outer=new Map,inside=0;
for(let y=0;y<L;y++)for(let x=0;x<L;x++)for(let [dx,dy]of [[1,0],[0,1]]){let X=(x+dx)%L,Y=(y+dy)%L,i=x+L*y,j=X+L*Y,k=[Math.min(i,j),Math.max(i,j)].join(',');if(edge.has(k))throw Error("dup");edge.add(k);let [t,a]=tileOf(x,y),[u,c]=tileOf(X,Y);if(t===u){if(!bonds.some(([i,j])=>i===Math.min(a,c)&&j===Math.max(a,c)))throw Error("local geometry");inside++}else{let k=[Math.min(a,c),Math.max(a,c)].join(',');outer.set(k,(outer.get(k)||0)+1)}}
if(edge.size!==2*K||inside!==M*bonds.length)throw Error("cover");
for(let [k,v]of outer){let [i,j]=k.split(',').map(Number);seam-=10n*BigInt(v)*conv(pow[M-2],conv(B[i],B[j]))[K-1]}
let Hraw=local+seam,den=5n*norm*BigInt(K),unit=10n**12n,num=Hraw*unit,up=num/den+(num%den>0n?1n:0n);if(num>up*den||num<=(up-1n)*den)throw Error("round");let stringify=a=>a.map(String);
return {id:s.id,L,M,K,nnz:q.size,transitions,localB,inside,outside:edge.size-inside,seamTypes:[...outer],N:stringify(N),H:stringify(H),B:B.map(stringify),Norm:String(norm),Local:String(local),Seam:String(seam),Hraw:String(Hraw),siteUpper12:String(up)};
}