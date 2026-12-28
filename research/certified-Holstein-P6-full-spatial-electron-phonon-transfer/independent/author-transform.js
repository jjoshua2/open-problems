function transform(q,M,g){
let occ14=[];function gen(n,d){let a=[];function rec(r,x){if(x.length===d){a.push(x);return}for(let i=0;i<=r;i++)rec(r-i,[...x,i])}rec(n,[]);return a}
occ14=gen(14,5);if(q.length!==occ14.length)throw Error("donor");let base=M+1,key=a=>a.reduce((z,x,i)=>z+x*base**i,0),rank=a=>a.reduce((s,x)=>s+x,0),qmap=new Map;for(let i=0;i<q.length;i++)if(rank(occ14[i])<=M)qmap.set(key(occ14[i]),BigInt(q[i]));
let occ=[],index=[];for(let m=0;m<=M;m++){occ[m]=gen(m,5);index[m]=new Map(occ[m].map((a,i)=>[key(a),i]))}
let root=occ[M].map(a=>[qmap.get(key(a)),0n]),states=gen(M,6);states.sort((a,b)=>rank(a)-rank(b)||key(a)-key(b));let dict=new Map,trans=[],F=[1n];for(let i=1;i<=M;i++)F.push(F[i-1]*BigInt(i));
let ζ=[[1n,0n],[0n,1n],[-1n,1n],[-1n,0n],[0n,-1n],[1n,-1n]],mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]+a[1]*b[1]],norm=a=>a[0]**2n+a[0]*a[1]+a[1]**2n,degreeNorm=Array(M+1).fill(0n),inputNorm=Array(M+1).fill(0n),vecCount=0;
for(let a of occ[M]){let n=rank(a),z=qmap.get(key(a));inputNorm[n]+=z*z*(F[M]/a.reduce((s,x)=>s*F[x],1n))}
for(let b of states){let n=rank(b),k=key(b),v;if(n===0)v=root;else{let j=b.findIndex(x=>x>0),p=dict.get(k-base**j),cap=M-n;v=occ[cap].map(a=>{let z=[0n,0n],k=key(a);for(let l=0;l<5;l++){let x=p[index[cap+1].get(k+base**l)],w=mul(x,ζ[((l+1)*j)%6]);z[0]+=w[0];z[1]+=w[1]}return z})}dict.set(k,v);vecCount+=v.length;let z=v[0];degreeNorm[n]+=norm(z)*(F[M]/b.reduce((s,x)=>s*F[x],1n));trans.push({b,n,z})}
for(let n=0;n<=M;n++)if(degreeNorm[n]!==6n**BigInt(n)*inputNorm[n])throw Error("unitary norm");
let [a,d=""]=g.split('.'),u=BigInt(a+d),v=6n*10n**BigInt(d.length),Z=0n;for(let r of trans){let z=u**BigInt(r.n)*v**BigInt(M-r.n);r.z=r.z.map(x=>x*z);Z+=norm(r.z)*(F[M]/r.b.reduce((s,x)=>s*F[x],1n))}
return{trans,Z,F,degreeNorm,inputNorm,vecCount,norm,mul,base,M}
}
function gram(t,mask,err){
let {trans,Z,F,norm,mul,base,M}=t,S=10n**15n,L=F[M],den=6n*L*Z,A=[],B=[],fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),cl=x=>x<0n?0n:x>S?S:x;
for(let i=0;i<6;i++)(mask>>i&1?A:B).push(i);
let pow=base**3,key=(b,e,a)=>{let x=0;for(let i=0;i<3;i++)x+=b[a[i]]*base**i;let k=a.indexOf(e);return(k+1)*pow+x},W=k=>{let x=k%pow,w=1n;for(let i=0;i<3;i++){w*=F[x%base];x=Math.floor(x/base)}return L/w},charge=k=>k>=pow?1:0,cols=new Map,raw=[0n,0n],scale=4*pow,conj=a=>[a[0]+a[1],-a[1]];
for(let e=0;e<6;e++)for(let r of trans){let b=Array.from({length:6},(_,j)=>r.b[(j-e+6)%6]),a=key(b,e,A),c=key(b,e,B),z=r.z;if(!cols.has(c))cols.set(c,[]);cols.get(c).push([a,z]);raw[charge(a)]+=W(a)*W(c)*norm(z)}
if(raw[0]+raw[1]!==den||raw[0]*2n!==den)throw Error("balanced norm");
let G=[new Map,new Map],visits=0;for(let [c,arr]of cols){let w=W(c);for(let i=0;i<arr.length;i++)for(let j=0;j<=i;j++){let [a,x]=arr[i],[b,y]=arr[j],k=Math.min(a,b)*scale+Math.max(a,b),z=a<=b?mul(x,conj(y)):mul(y,conj(x)),n=charge(a);if(charge(b)!==n)throw Error("block");let p=G[n].get(k);if(!p)G[n].set(k,[w*z[0],w*z[1]]);else{p[0]+=w*z[0];p[1]+=w*z[1]}visits++}}
let pur=[],trace=[];for(let n=0;n<2;n++){let p=0n,tr=0n;for(let [k,z]of G[n]){let a=Math.floor(k/scale),b=k%scale,w=W(a)*W(b);p+=w*norm(z)*BigInt(a===b?1:2);if(a===b){if(z[1]!==0n)throw Error("nonreal diag");tr+=W(a)*z[0]}}if(tr!==raw[n])throw Error("trace");pur.push(p);trace.push(tr)}
let total=pur[0]+pur[1],pL=fl(total*S,den*den),pU=ce(total*S,den*den),entropy=[S-cl(pU+2n*err),S-cl(pL-2n*err)],rank=ce(S,S-entropy[0]);
return JSON.parse(JSON.stringify({mask,A,B,columns:cols.size,visits,entries:G.map(x=>x.size),raw,pur,total,den,trialEntropy:[S-pU,S-pL],entropy,rank,gain:entropy[0]-S/2n},(k,v)=>typeof v==='bigint'?String(v):v))
}
return {transform,gram};