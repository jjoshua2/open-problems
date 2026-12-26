function torus(a,b,L=8,jx=1,jy=1){const n=a*b,E=[];for(let y=0;y<b;y++)for(let x=0;x<a;x++){let i=x+a*y;E.push([i,(x+1)%a+a*y],[i,x+a*((y+1)%b)])}let N=1<<n,d=new Float64Array(N),q=new Float64Array(N).fill(1),u=new Float64Array(N),h=3*L/(L-1);
for(let m=0;m<N;m++)for(let k=0;k<E.length;k++){let [i,j]=E[k];d[m]+=(k%2?jy:jx)*(((m>>i)^(m>>j))&1?-1:1)}
for(let it=0;it<150;it++){let mx=0;for(let m=0;m<N;m++){let z=(E.length+d[m])*q[m];for(let t=0;t<n;t++)z+=h*q[m^(1<<t)];u[m]=z;mx=Math.max(mx,z)}for(let m=0;m<N;m++)u[m]/=mx;[q,u]=[u,q]}
let arr=Array.from(q,v=>Math.round(v*1000000));return arr}
function witness(a,b,arr,L){let n=a*b,E=[];for(let y=0;y<b;y++)for(let x=0;x<a;x++){let i=x+a*y;E.push([i,(x+1)%a+a*y],[i,x+a*((y+1)%b)])}let q=arr.map(BigInt),norm=0n,x=0n,z=[0n,0n];for(let m=0;m<1<<n;m++){norm+=q[m]**2n;for(let t=0;t<n;t++)x+=q[m]*q[m^(1<<t)];for(let t=0;t<E.length;t++){let [i,j]=E[t];z[t%2]+=(((m>>i)^(m>>j))&1?-1n:1n)*q[m]**2n}}let num=-3n*BigInt(L*L)*x-BigInt(L*(L-1))*(z[0]+z[1]),den=norm*BigInt(n);return {a,b,L,num:String(num),den:String(den),per:Number(num)/Number(den)/L**2,x:String(x),z:z.map(String),norm:String(norm)}}
function verify(W){
const u=witness(3,3,W["3x3"],8),a=witness(5,2,W["5x2-a"],8),b=witness(5,2,W["5x2-b"],8);
const d1=BigInt(a.z[0])-BigInt(a.z[1]),d2=BigInt(b.z[0])-BigInt(b.z[1]);if(!(d1<0n&&d2>0n))throw Error("bracket");
const den=d2*BigInt(a.den)-d1*BigInt(b.den),x=d2*BigInt(a.x)-d1*BigInt(b.x),z=d2*BigInt(a.z[0])-d1*BigInt(b.z[0]);if(z!==d2*BigInt(a.z[1])-d1*BigInt(b.z[1]))throw Error("isotropy");
const x0=BigInt(u.x),z0=BigInt(u.z[0]),den0=BigInt(u.den);if(z0!==BigInt(u.z[1]))throw Error("3x3 symmetry");
const p=z0*den,q=x0*z-z0*x,D=den0*z,r=D-p-q;if(p<0n||q<0n||r<0n)throw Error("mixture positivity");
// p/D times 5x2 mixture, q/D times |+> product, r/D times maximally mixed.
if(p*z*den0!==z0*D*den|| (p*x+q*den)*den0!==x0*D*den)throw Error("shared moment");
const prior={8:-31668742n,10:-31735987n},rows=[];
for(const L of [8,10]){let common=-3n*BigInt(L*L)*x0-2n*BigInt(L*(L-1))*z0,own=-3n*BigInt(L*L)*x-2n*BigInt(L*(L-1))*z;
for(const [num,dd] of [[common,den0],[own,den]])if(num*10000000n>=prior[L]*BigInt(L*L)*dd)throw Error("not strict");
rows.push({L,common:{num:String(common),den:String(den0)},own:{num:String(own),den:String(den)},commonPer:Number(common)/Number(den0)/L**2,ownPer:Number(own)/Number(den)/L**2});}
return {u,a,b,sharedMix:[p,q,r,D].map(String),isotropic:[x,z,den].map(String),rows};
}
