function integrator(){
const abs=x=>x<0n?-x:x,gcd=(a,b)=>b?gcd(b,a%b):abs(a),R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero d");let g=gcd(a,b);if(b<0n)g=-g;return [a/g,b/g]},z=R(0),one=R(1),plus=(a,b)=>R(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>plus(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),sc=(a,n,d=1n)=>mul(a,R(n,d)),fmt=a=>a.join("/"),parse=s=>R(...s.split("/")),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1];let fac=[1n];for(let i=1;i<=200;i++)fac.push(fac.at(-1)*BigInt(i));const F=n=>fac[n],C=(n,k)=>F(n)/(F(k)*F(n-k)),pow=(a,n)=>n>=0?R(a[0]**BigInt(n),a[1]**BigInt(n)):R(a[1]**BigInt(-n),a[0]**BigInt(-n));
const key=a=>a.join(","),unkey=s=>s.split(",").map(Number),sum=(a,b)=>a.map((x,i)=>x+b[i]);
function acc(m,k,v){if(v[0]===0n)return;let a=plus(m.get(k)||z,v);if(a[0])m.set(k,a);else m.delete(k)}
let M0=new Map(),K0=new Map(),charge0=new Map(),kernel0=new Map(),W0=new Map();
function moment(a){let k=key(a);if(M0.has(k))return M0.get(k);let [x,y,z0,r]=a;if((x|y|z0)&1)return z;let half=(x+y+z0)/2,angular=R(F(x)*F(y)*F(z0)*F(half),F(x/2)*F(y/2)*F(z0/2)*F(2*half+1)),n=x+y+z0+r;if(n+2<0)throw Error("radial");let out=mul(angular,R(F(n+2),2n**BigInt(n+1)));M0.set(k,out);return out;}
function gradPair(a,b){let k=key([...a,...b]);if(K0.has(k))return K0.get(k);let s=sum(a,b),v=z;for(let i=0;i<3;i++)if(a[i]&&b[i]){let t=[...s];t[i]-=2;v=plus(v,sc(moment(t),a[i]*b[i]))}let c=a[3]*(b[0]+b[1]+b[2])+b[3]*(a[0]+a[1]+a[2])+a[3]*b[3];if(c){let t=[...s];t[3]-=2;v=plus(v,sc(moment(t),c))}K0.set(k,v);return v;}
// Direct multivariate multinomial expansion of (1+t/2) K² (1+K[t+t²/4-w·u/2-u²/4])^-2,
// avoid author derivative recurrence.
function charge(a){let id=key(a);if(charge0.has(id))return charge0.get(id);let [x,y,z0,r]=a,p=new Map;for(let qx=0;qx<=x/2;qx++)for(let qy=0;qy<=y/2;qy++)for(let qz=0;qz<=z0/2;qz++){let lx=x-2*qx,ly=y-2*qy,lz=z0-2*qz,lc=lx+ly+lz,qc=qx+qy+qz;for(let num=0;num<=1&&num<=r;num++)for(let tq=0;tq<=(r-num)/2;tq++){let tl=r-num-2*tq,n=lc+qc+tl+tq;let sign=(n+r+lc+qc)%2?-1n:1n;
let a0=F(x)*F(y)*F(z0)*F(r)*F(n)*BigInt(n+1)*sign,b0=F(lx)*F(ly)*F(lz)*F(qx)*F(qy)*F(qz)*F(tl)*F(tq)*2n**BigInt(lc+2*qc+2*tq+num);
acc(p,key([lx,ly,lz,n+2]),neg(R(a0,b0)));
}}acc(p,key([0,0,0,0]),moment(a));let atzero=z;for(let[k,v]of p)if(unkey(k).slice(0,3).every(x=>x===0))atzero=plus(atzero,v);if(atzero[0]!==0n)throw Error("charge neutrality "+id);charge0.set(id,p);return p;}
function deriv(p,rate,radial){let q=new Map;for(let [k,v]of p){let n=Number(k);acc(q,String(n-(radial?2:1)),sc(v,n));if(rate)acc(q,String(n-(radial?1:0)),sc(v,-rate))}return q}
function kernel(x,y,zz,n){
let k=key([x,y,zz,n]);if(kernel0.has(k))return kernel0.get(k);if(x%2||y%2)return [z,z];let a=x/2,b=y/2,m=a+b,factor=R(F(x)*F(y),F(a)*F(b)*2n**BigInt(m));
let bare=new Map([["-1",one]]),exp=new Map;
// Explicit residue sum for 4^n/(k²(k²+4)^n), no recurrence.
for(let i=0;i<n;i++)for(let j=0;j<n-i;j++){let c=n-1-i-j;acc(exp,String(i-1),R(-C(n+c-1,c),F(i)*2n**BigInt(j)*4n**BigInt(c)))}
for(let i=0;i<m;i++){bare=deriv(bare,0,true);exp=deriv(exp,2,true)}
for(let i=0;i<zz;i++){bare=deriv(bare,0,false);exp=deriv(exp,2,false)}
const ev=p=>{let t=z;for(let [k,v]of p)t=plus(t,mul(v,pow(R(15),Number(k))));return mul(t,factor)};
let out=[ev(bare),ev(exp)];kernel0.set(k,out);return out;}
function W(a,b){let id=key([...a,...b]);if(W0.has(id))return W0.get(id);let combined=new Map;for(let [k,v]of charge(a))for(let [l,w]of charge(b)){let x=unkey(k),y=unkey(l),s=sum(x,y);if(s[0]%2||s[1]%2)continue;acc(combined,key(s),(x[0]+x[1]+x[2])%2?neg(mul(v,w)):mul(v,w))};let o=[z,z];for(let[k,v]of combined){let s=kernel(...unkey(k));o[0]=plus(o[0],mul(v,s[0]));o[1]=plus(o[1],mul(v,s[1]))}W0.set(id,o);return o;}
function matrix(a,b){let norm=z,bare=z,exp=z; // group potential product coefficients, directly compute gradient cross terms
let pp=new Map;for(let [k,c]of a)for(let[l,e]of b){let x=unkey(k),y=unkey(l),s=sum(x,y),v=mul(c,e),a0=x.slice(0,4),a1=x.slice(4),b0=y.slice(0,4),b1=y.slice(4),m0=moment(s.slice(0,4)),m1=moment(s.slice(4));acc(pp,key(s),v);bare=plus(bare,sc(mul(v,plus(mul(gradPair(a0,b0),m1),mul(m0,gradPair(a1,b1)))),1,2));}
for(let [k,v]of pp){let s=unkey(k),a=s.slice(0,4),b=s.slice(4),w=W(a,b);norm=plus(norm,mul(v,mul(moment(a),moment(b))));bare=plus(bare,mul(v,w[0]));exp=plus(exp,mul(v,w[1]));}return {norm,bare,exp};}
const poly=a=>new Map(a.map(([k,v])=>[k,parse(v)]));
function combine(arr,coef){let p=new Map;for(let i=0;i<arr.length;i++)for(let [k,v]of arr[i])acc(p,k,mul(v,coef[i]));return p}
let eSum=one,term=one;for(let i=1;i<=160;i++){term=sc(term,30,i);eSum=plus(eSum,term)} // e^30 positive; next-to-last ratio <1/4 yields remainder < term
const elo=div(one,plus(eSum,term)),ehi=div(one,eSum),ceil=(x,D)=>{let n=x[0]*D,d=x[1];return n>=0n?(n+d-1n)/d:n/d};
function end(m){let shifted=div(plus(m.bare,mul(m.exp,m.exp[0]<0n?elo:ehi)),m.norm),total=sub(shifted,one);return {shifted:fmt(shifted),total:fmt(total),upperFHa:String(ceil(total,10n**15n))}}
return {R,plus,sub,mul,div,sc,fmt,parse,cmp,poly,combine,matrix,end,moment,charge,kernel,gradPair};
}
function audit(basis,row,prior,receipt,data){
let A=integrator(),B=basis.b.map(A.poly),q=row.coefficients.map(x=>A.R(x,10n**15n)),n=B.length,P=10n**80n,F=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),C=(n,d)=>-F(-n,d),I=x=>[F(x[0]*P,x[1]),C(x[0]*P,x[1])],ia=(a,b)=>[a[0]+b[0],a[1]+b[1]],is=(a,b)=>[a[0]-b[1],a[1]-b[0]],mi=x=>x.reduce((a,b)=>a<b?a:b),ma=x=>x.reduce((a,b)=>a>b?a:b),im=(a,b)=>{let x=a.flatMap(y=>b.map(z=>y*z));return[F(mi(x),P),C(ma(x),P)]},range=n=>Array.from({length:n},(_,i)=>i);
if(n!==33||JSON.stringify(data.b)!==JSON.stringify(basis.b)||JSON.stringify(data.coefficients)!==JSON.stringify(row.coefficients)||JSON.stringify(data.names)!==JSON.stringify(basis.names))throw Error("basis mismatch");
let t=A.R(1),sum=t;for(let j=1;j<=320;j++){t=A.sc(t,30,j);sum=A.plus(sum,t)}let tail=A.sc(t,30,321-30),elo=A.div(A.R(1),A.plus(sum,tail)),ehi=A.div(A.R(1),sum);
function en(m){let lo=A.plus(m.bare,A.mul(m.exp,m.exp[0]<0n?ehi:elo)),hi=A.plus(m.bare,A.mul(m.exp,m.exp[0]<0n?elo:ehi));return[lo,hi]}
const G=[],H=[],M=[],mom={norm:A.R(0),bare:A.R(0),exp:A.R(0)};let count=0,contains=(old,x)=>BigInt(old[0])*10n**20n<=x[0]&&BigInt(old[1])*10n**20n>=x[1];
for(let i=0;i<n;i++){G.push([]);H.push([]);M.push([]);for(let j=0;j<=i;j++){let m=A.matrix(B[i],B[j]),m0=Object.fromEntries(Object.entries(m).map(([k,x])=>[k,A.fmt(x)]));if(JSON.stringify(m0)!==JSON.stringify(basis.matrices[i][j])||JSON.stringify(m0)!==JSON.stringify(prior.M[i][j]))throw Error("rational mismatch "+i+","+j);M[i][j]=m0;G[i][j]=I(m.norm);let e=en(m);H[i][j]=[I(e[0])[0],I(e[1])[1]];if(!contains(receipt.Gram[i][j],G[i][j])||!contains(receipt.Hshift[i][j],H[i][j]))throw Error("interval mismatch "+i+","+j);let w=A.sc(A.mul(q[i],q[j]),i===j?1:2);for(let k in mom)mom[k]=A.plus(mom[k],A.mul(w,m[k]));count++}}
let witness=A.combine(B,q),priorWitness=A.poly(row.witness),newWitness=A.poly(receipt.witness);if(witness.size!==479||priorWitness.size!==479||newWitness.size!==479||[...witness].some(([k,v])=>A.cmp(v,priorWitness.get(k))!==0n||A.cmp(v,newWitness.get(k))!==0n))throw Error("witness");
let exact=Object.fromEntries(Object.entries(mom).map(([k,v])=>[k,A.fmt(v)]));if(JSON.stringify(exact)!==JSON.stringify(row.exact)||JSON.stringify(exact)!==JSON.stringify(prior.exact))throw Error("q exact");
let ee=en(mom).map(x=>A.sub(A.div(x,mom.norm),A.R(1))),E=[I(ee[0])[0],I(ee[1])[1]];
const get=(a,i,j)=>i>=j?a[i][j]:a[j][i];function quotientProduct(a,b,d){let v=a.flatMap(x=>b.map(y=>x*y)),lo=mi(v),hi=ma(v);return[F(lo,lo<0n?d[0]:d[1]),C(hi,hi<0n?d[1]:d[0])]}
function ld(A,order,shift=null){let T=order.map((i,k)=>order.slice(0,k+1).map(j=>shift?is(get(A,i,j),im(shift,get(G,i,j))):get(A,i,j).slice())),ps=[];for(let i=0;i<n;i++){let d=T[i][i];if(d[0]<=0n)throw Error("pivot"+i);ps.push(d);for(let j=i+1;j<n;j++)for(let k=j;k<n;k++)T[k][j]=is(T[k][j],quotientProduct(T[j][i],T[k][i],d))}return ps}
let gram=ld(G,range(n)),pole=A.R(-625101507,10n**15n),pivots=ld(H,[...range(n-1).map(i=>i+1),0],I(pole)),upper= C(E[1],10n**65n),L=-1000000625101507n;if(upper!==-1000000625101506n)throw Error("upper");let unit=1000n,rounded=[F(L+unit/2n,unit),F(upper+unit/2n,unit)];if(rounded[0]!==rounded[1]||rounded[0]!==-1000000625102n)throw Error("round");
return{count,exact,witnessTerms:witness.size,E,gram,pivots,rounded,upper,expBounds:[A.fmt(elo),A.fmt(ehi)]}}
