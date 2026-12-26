function radialAlt(rows,transfers){
const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a},Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},parse=s=>{s=String(s);if(s.includes('/'))return Q(...s.split('/'));if(s.includes('.')){let[a,b]=s.split('.');return Q(a+b,10n**BigInt(b.length));}return Q(s);},plus=(a,b)=>Q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>plus(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],eq=(a,b)=>a[0]*b[1]===b[0]*a[1],str=a=>a.join('/');
let scale=10n**220n,ceil=(a,b)=>(a+b-1n)/b;function atan(m,n){let L=0n,H=0n;for(let k=0n;k<n;k++){let d=(2n*k+1n)*m**(2n*k+1n),l=scale/d,u=ceil(scale,d);if(k%2n){L-=u;H-=l}else{L+=l;H+=u}}if(n%2n)L-=ceil(scale,(2n*n+1n)*m**(2n*n+1n));else H+=ceil(scale,(2n*n+1n)*m**(2n*n+1n));return[Q(L,scale),Q(H,scale)];}
let [l,h]=atan(5n,190n),[m,n]=atan(239n,120n),pi=[sub(mul(Q(16),l),mul(Q(4),n)),sub(mul(Q(16),h),mul(Q(4),m))],out=[];
for(let c of rows){let w=parse(c.omega),a=parse(c.a),a2=mul(a,a),g=div(mul(w,a2),Q(2)),P=c.coefficients.map(BigInt);if(P[1]*a[1]!==P[0]*a[0])throw Error('cusp');let degree=P.length-1;
let moment=[Q(1,2),div(Q(1),mul(Q(2),g))];for(let j=2;j<=2*degree+3;j++)moment.push(div(mul(Q(j-1),moment[j-2]),mul(Q(2),g)));
let pp=Array(2*degree+1).fill(0n),ij=pp.slice();for(let i=0;i<=degree;i++)for(let j=i;j<=degree;j++){let z=P[i]*P[j]*BigInt(i===j?1:2);pp[i+j]+=z;ij[i+j]+=z*BigInt(i*j);}
let S=[Q(0),Q(0)],H=[Q(0),Q(0)],V=[Q(0),Q(0)];
for(let s=0;s<pp.length;s++){let p=Q(pp[s]);let i=(s+1)%2===1?0:1,j=1-i;S[i]=plus(S[i],mul(p,moment[s+1]));V[i]=plus(V[i],mul(p,moment[s+3]));let K=plus(neg(mul(mul(g,Q(s)),mul(p,moment[s+1]))),mul(mul(g,g),mul(p,moment[s+3])));if(s>0&&ij[s])K=plus(K,mul(Q(ij[s]),moment[s-1]));
H[i]=plus(H[i],plus(div(K,a2),mul(div(mul(w,w),Q(4)),mul(a2,mul(p,moment[s+3])))));H[j]=plus(H[j],div(mul(p,moment[s]),a));
}
if(S.some((x,i)=>!eq(x,parse(c.norm_pair[i])))||H.some((x,i)=>!eq(x,parse(c.energy_pair[i]))))throw Error("moment "+c.id);
let z=c.sqrt_pi_gamma.map(parse);if(lt(div(pi[0],g),mul(z[0],z[0]))||lt(mul(z[1],z[1]),div(pi[1],g)))throw Error('root');function interval(A){let v=z.map(t=>plus(A[0],mul(A[1],t)));return lt(v[0],v[1])?v:[v[1],v[0]];}let norm=interval(S);if(norm[0][0]<=0n)throw Error('norm');function energy(P){let e=interval(P),a=e.flatMap(x=>norm.map(n=>div(x,n)));a.sort((x,y)=>lt(x,y)?-1:lt(y,x)?1:0);return [a[0],a.at(-1)];}
let E=energy(H);if(!eq(E[0],parse(c.relative_energy[0]))||!eq(E[1],parse(c.relative_energy[1])))throw Error("E");let tr=transfers.find(x=>x.id===c.id),transfer=null;if(tr){let w0=parse(tr.frequency_exact),t=div(mul(sub(mul(w0,w0),mul(w,w)),a2),Q(4)),J=H.map((x,i)=>plus(x,mul(t,V[i]))),R=energy(J);if(!eq(R[0],parse(tr.relative_energy[0]))||!eq(R[1],parse(tr.relative_energy[1]))||!eq(plus(w0,R[1]),parse(tr.upper_total)))throw Error('transfer');transfer={w:str(w0),relative:R.map(str),upper:str(plus(w0,R[1]))};}
out.push({id:c.id,transfer,S:S.map(str),H:H.map(str),norm:norm.map(str),relative:E.map(str),upper:str(plus(w,E[1])),degree});}
return out;
}