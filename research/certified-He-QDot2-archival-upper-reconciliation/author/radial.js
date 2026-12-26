function radialReplay(rows,transfers=[]){const abs=x=>x<0n?-x:x,gcd=(a,b)=>b?gcd(b,a%b):abs(a),r=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},q=s=>{s=String(s);if(s.includes("/"))return r(...s.split("/"));if(!s.includes("."))return r(s);let[a,b]=s.split(".");return r(BigInt(a+b),10n**BigInt(b.length))},add=(a,b)=>r(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>r(a[0]*b[0],a[1]*b[1]),div=(a,b)=>r(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]<=a[1]*b[0],eq=(a,b)=>String(a)===String(b),str=a=>a.map(String).join("/"),Z=r(0);
function atan(d,n){let s=Z;for(let k=0;k<n;k++)s=add(s,r(k%2?-1:1,BigInt(2*k+1)*BigInt(d)**BigInt(2*k+1)));let t=add(s,r(n%2?-1:1,BigInt(2*n+1)*BigInt(d)**BigInt(2*n+1)));return cmp(s,t)?[s,t]:[t,s]}
let a=atan(5,200),b=atan(239,125),pi=[sub(mul(r(16),a[0]),mul(r(4),b[1])),sub(mul(r(16),a[1]),mul(r(4),b[0]))];
let out=[];for(let c of rows){let w=q(c.omega),a=q(c.a),g=div(mul(w,mul(a,a)),r(2)),P=c.coefficients.map(BigInt);if(P[1]*a[1]!==P[0]*a[0])throw Error("cusp");
let M=[r(1,2),div(r(1),mul(r(2),g))];for(let j=2;j<2*P.length+4;j++)M[j]=div(mul(r(j-1),M[j-2]),mul(r(2),g));
function convolution(A,B){let out=Array(A.length+B.length-1).fill(0n);for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)out[i+j]+=A[i]*B[j];return out}
function integrate(A,power){let u=Z,v=Z;for(let i=0;i<A.length;i++){let j=i+power,t=mul(r(A[i]),M[j]);if(j%2)u=add(u,t);else v=add(v,t)}return[u,v]}
let PP=convolution(P,P),D=Array(P.length+1).fill(0n);for(let i=1;i<P.length;i++)D[i-1]+=BigInt(i)*P[i]*g[1];for(let i=0;i<P.length;i++)D[i+1]-=g[0]*P[i];
let S=integrate(PP,1),K=integrate(convolution(D,D),1),V=integrate(PP,3),C=integrate(PP,0);
let H=[0,1].map(i=>add(add(div(K[i],mul(r(g[1]*g[1]),mul(a,a))),mul(div(mul(w,w),r(4)),mul(mul(a,a),V[i]))),div(C[i],a)));
if(!S.every((v,i)=>eq(v,q(c.norm_pair[i])))||!H.every((v,i)=>eq(v,q(c.energy_pair[i]))))throw Error("moments "+c.id);
let zz=c.sqrt_pi_gamma.map(q);if(!(cmp(mul(zz[0],zz[0]),div(pi[0],g))&&cmp(div(pi[1],g),mul(zz[1],zz[1]))))throw Error("sqrt");
function e(A){let l=add(A[0],mul(A[1],zz[0])),u=add(A[0],mul(A[1],zz[1]));return cmp(l,u)?[l,u]:[u,l]}
let norm=e(S),E=e(H);if(norm[0][0]<=0n)throw Error("norm");
let vals=[];for(let x of E)for(let y of norm)vals.push(div(x,y));let lo=vals.reduce((a,b)=>cmp(a,b)?a:b),hi=vals.reduce((a,b)=>cmp(a,b)?b:a);
if(!eq(lo,q(c.relative_energy[0]))||!eq(hi,q(c.relative_energy[1]))||!eq(add(w,hi),q(c.upper_trial_total_at_low_frequency)))throw Error("Rayleigh");
let tr=transfers.find(x=>x.id===c.id),transfer=null;if(tr){let w0=q(tr.frequency_exact),d=div(mul(sub(mul(w0,w0),mul(w,w)),mul(a,a)),r(4)),HT=H.map((v,i)=>add(v,mul(d,V[i]))),num=e(HT),qq=[];for(let x of num)for(let y of norm)qq.push(div(x,y));let L=qq.reduce((a,b)=>cmp(a,b)?a:b),U=qq.reduce((a,b)=>cmp(a,b)?b:a);if(!eq(L,q(tr.relative_energy[0]))||!eq(U,q(tr.relative_energy[1]))||!eq(add(w0,U),q(tr.upper_total)))throw Error('transfer');transfer={w:str(w0),relative:[str(L),str(U)],upper:str(add(w0,U))}}out.push({id:c.id,transfer,S:S.map(str),H:H.map(str),norm:norm.map(str),relative:[str(lo),str(hi)],upper:str(add(w,hi)),degree:P.length-1});}return out;}
if(typeof module!=="undefined")module.exports={radialReplay};
