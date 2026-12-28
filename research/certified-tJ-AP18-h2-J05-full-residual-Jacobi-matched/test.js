function test(e,vec,old){
const mix=[1000000,-1765737,-1566950,34971,1917650,-905715],N=e.N,q=e.Z();let maxq=0;for(let i=0;i<N;i++){let v=0;for(let j=0;j<6;j++)v+=mix[j]*vec[j][i];if(!Number.isSafeInteger(v))throw Error("q");q[i]=v;maxq=Math.max(maxq,Math.abs(v))}
const dot=(a,b)=>{let d=0n;for(let i=0;i<a.length;i++)d+=BigInt(a[i])*BigInt(b[i]);return d},Hq=e.apply(q,'full'),Z=dot(q,q),E=dot(q,Hq);
if(String(E)!==old.num||String(8n*Z)!==old.den)throw Error("prior exact");
const rd=(a,b)=>{let neg=a<0n;if(neg)a=-a;let r=(2n*a+b)/(2n*b);return Number(neg?-r:r)},s=rd(E,Z);
let R=e.Z(),maxR=0,maxJac=0n,maxDen=1n,den=new Uint8Array(N),Dhist={};const unlike=(a,b)=>a!==0&&b!==0&&a!==b?1:0,occ=(m,i)=>m>>(2*i)&3,cache=new Int8Array(1<<18).fill(-1);
function local(m){if(cache[m]>=0)return cache[m];let k=0;for(let [i,j]of e.edges)k+=unlike(occ(m,i),occ(m,j));cache[m]=k;return k}
for(let {k,q:kk,offset,na,nb}of e.blocks){let A=e.st[k],B=e.st[kk];for(let a=0;a<na;a++)for(let b=0;b<nb;b++){let i=offset+a*nb+b,x=A[a],y=B[b],h=local(x)+local(y);for(let [u,v]of e.seams)h+=unlike(occ(x,u),occ(y,v));let d=-2*h-s;if(d<=0||d>255)throw Error("denom");den[i]=d;Dhist[d]=(Dhist[d]||0)+1;let r=Hq[i]-s*q[i];if(!Number.isSafeInteger(r))throw Error("residual");R[i]=r;let aR=Math.abs(r),bR=BigInt(aR),bd=BigInt(d);if(aR>maxR)maxR=aR;if(bR*maxDen>maxJac*bd){maxJac=bR;maxDen=bd}}}
let raw=e.Z(),jac=e.Z();for(let i=0;i<N;i++){let r=BigInt(R[i]);raw[i]=rd(r*1000000n,BigInt(maxR));jac[i]=rd(r*maxDen*1000000n,BigInt(den[i])*maxJac)}
const F=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-F(-a,b),T=10n**12n;
function arm(v){let Hv=e.apply(v,'full'),a=Z,b=dot(q,v),c=dot(v,v),d=E,h=dot(q,Hv),hh=dot(v,Hv);if(h!==dot(v,Hq))throw Error("H hermitian");if(a*c<=b*b)throw Error("Gram");
let mu=Number(d)/Number(a),u=Number(b)/Number(a),vnorm=Number(c)/Number(a)-u*u,off=(Number(h)/Number(a)-u*mu)/Math.sqrt(vnorm),ev=(Number(hh)/Number(a)-2*u*Number(h)/Number(a)+u*u*mu)/vnorm,l=(mu+ev)/2-Math.hypot((mu-ev)/2,off),t=-off/(ev-l)/Math.sqrt(vnorm),p=[BigInt(Math.round((1-t*u)*1e9)),BigInt(Math.round(t*1e9))],p0=p[0],p1=p[1],norm=p0*p0*a+2n*p0*p1*b+p1*p1*c,num=p0*p0*d+2n*p0*p1*h+p1*p1*hh,den=8n*norm,U=ce(num*T,den),L=U-1n,pass=l=>{let x=d*T-8n*l*a,y=h*T-8n*l*b,z=hh*T-8n*l*c;return x>0n&&x*z>y*y};while(!pass(L)&&L>U-1000n)L--;if(!pass(L))throw Error("span");
return{G:[a,b,c],H8:[d,h,hh],coeff:p,num,den,ray:[F(num*T,den),U],span:[L,U],nonzero:v.reduce((n,x)=>n+(x!==0),0)}}
return {Z,E,maxq,s,maxR,maxJac,maxDen,Dhist,raw:arm(raw),jac:arm(jac)};}