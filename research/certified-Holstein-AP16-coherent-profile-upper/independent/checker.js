module.exports = function audit(q0,p,opt,basis,coeff,controls){
let pop=x=>{let n=0;for(;x;x&=x-1)n++;return n},masks=[],ix=new Int32Array(65536).fill(-1);
for(let x=0;x<65536;x++)if(pop(x)===8){ix[x]=masks.length;masks.push(x)}
let links=[],seams=0;for(let x of masks)for(let i=0;i<16;i++)if(x&(1<<i))for(let j of [(i+1)%16,(i+15)%16])if(!(x&(1<<j))){let y=x^(1<<i)^(1<<j),sign=(-1)**(pop(x&((1<<i)-1))+pop((x^(1<<i))&((1<<j)-1))),tw=Math.abs(i-j)===15?-1:1;if(sign*tw!==1)throw Error("CAR");links.push([ix[x],ix[y]]);if(tw<0)seams++}
let Q=[q0,p,opt].map(a=>a.map(BigInt)),adj=masks.map(()=>[]);for(let [i,j] of links)adj[i].push(j);
const S=10n**40n,D=80000n,F=40000n,T=10n**12n,floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b);
let ec=new Map,fac=[1n];for(let i=1;i<=60;i++)fac.push(fac.at(-1)*BigInt(i));
function exp(n){if(ec.has(n))return ec.get(n);let a=BigInt(n);if(a<0n||a>5n*D)throw Error("range");function sum(k){let y=0n;for(let j=0;j<=k;j++)y+=(-1n)**BigInt(j)*a**BigInt(j)*D**BigInt(k-j)*(fac[k]/fac[j]);return [y,D**BigInt(k)*fac[k]]}let [l,ld]=sum(59),[h,hd]=sum(60),z=[floor(l*S,ld),ceil(h*S,hd)];if(z[0]<=0n||z[0]>z[1]||z[1]>S)throw Error("exp");ec.set(n,z);return z}
let elo=null,ehi=null;for(let i=0;i<masks.length;i++){let s=adj[i].reduce((r,j)=>r-Q[0][j],0n)*10n**10n,l=floor(s,Q[0][i]),h=ceil(s,Q[0][i]);if(elo===null||elo>l)elo=l;if(ehi===null||ehi<h)ehi=h}
let A=(elo-9n*10n**10n)*100n,L=-23979930097600n;
function prob(U,k){let P=1000000n,m=(P-k)*A+k*L-P*U,det=m*m-36n*k*(P-k)*T*T;return {pass:m>0n&&det>0n,margin:String(m),det:String(det)}}
function run(basis,coeff){let ds=basis.map(({a,b})=>masks.map(x=>Int16Array.from({length:16},(_,i)=>-150-a*(2*((x>>i)&1)-1)-b*(2*((x>>((i+15)%16))&1)+2*((x>>((i+1)%16))&1)-2))));
let rows=[],G=[0n,0n],H=[0n,0n],keys=new Set,groups=0;
function add(map,k,v){map.set(k,(map.get(k)||0n)+v);keys.add(k)}
function dist(a,b){let s=0;for(let i=0;i<16;i++)s+=(a[i]-b[i])**2;return s}
function evalm(map){let y=[0n,0n];for(let [n,c] of map){let e=exp(n);y[0]+=c*e[c<0n?1:0];y[1]+=c*e[c<0n?0:1]}return y}
for(let u=0;u<basis.length;u++)for(let v=0;v<=u;v++){let gm=new Map,hm=new Map,a=ds[u],b=ds[v],q=Q[basis[u].k],p=Q[basis[v].k];for(let i=0;i<masks.length;i++){let e=dist(a[i],b[i]),d=0;for(let j=0;j<16;j++)d+=a[i][j]*b[i][j]+300*((masks[i]>>j)&1)*(a[i][j]+b[i][j]);add(gm,e,q[i]*p[i]);add(hm,e,q[i]*p[i]*BigInt(d))}for(let [i,j] of links)add(hm,dist(a[i],b[j]),-F*q[i]*p[j]);groups+=gm.size+hm.size;let g=evalm(gm),h=evalm(hm);rows.push({u,v,G:g.map(String),H:h.map(String),Ggroups:gm.size,Hgroups:hm.size});let w=BigInt(coeff[u])*BigInt(coeff[v])*(u===v?1n:2n);for(let k=0;k<2;k++){G[k]+=w*g[w<0n?1-k:k];H[k]+=w*h[w<0n?1-k:k]}}
if(G[0]<=0n||H[1]>=0n)throw Error("sign");let E=[floor(H[0]*T,F*G[0]),ceil(H[1]*T,F*G[1])],k=0n,j=500000n;while(j-k>1n){let m=(k+j)/2n;if(prob(E[1],m).pass)k=m;else j=m}return {rows,G:G.map(String),H:H.map(String),E12:E.map(String),groups,expUnique:keys.size-Number(keys.has(0)),maxExp:Math.max(...keys),probability:{k:String(k),pass:prob(E[1],k),next:prob(E[1],k+1n)}}}
return {states:masks.length,directed:links.length,seams,electronic:[String(elo),String(ehi)],A:String(A),scale:String(S),main:run(basis,coeff),controls:controls.map(c=>({name:c.name,...run(c.basis,c.coeff)}))}
};
