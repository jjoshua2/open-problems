function independent(w){
const B=10n**60n,D=10n**12n,fl=(a,b)=>{if(b<=0n)throw Error("den");return a>=0n?a/b:-((-a+b-1n)/b)},ce=(a,b)=>-fl(-a,b),q=(a,b=1n)=>[fl(BigInt(a)*B,BigInt(b)),ce(BigInt(a)*B,BigInt(b))],Z=q(0n),O=q(1n),plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>plus(a,neg(b)),min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y),mul=(a,b)=>{let v=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[fl(min(v),B),ce(max(v),B)]},scale=(a,k,n=1n)=>{k=BigInt(k);n=BigInt(n);return k>=0n?[fl(a[0]*k,n),ce(a[1]*k,n)]:[fl(a[1]*k,n),ce(a[0]*k,n)]},div=(a,b)=>{if(b[0]<=0n)throw Error("den");let v=a.flatMap(x=>b.map(y=>[fl(x*B,y),ce(x*B,y)]));return[min(v.map(x=>x[0])),max(v.map(x=>x[1]))]},sq=a=>{let v=a.map(x=>x*x);return[a[0]<=0n&&a[1]>=0n?0n:fl(min(v),B),ce(max(v),B)]},sum=a=>a.reduce(plus,Z);
function parse(x){let s=String(x);if(s.includes("/"))return q(...s.split("/"));let [a,b=""]=s.split(".");return q(BigInt(a+b),10n**BigInt(b.length))}
function isqrt(n){if(n<0n)throw Error("sqrt");let lo=0n,hi=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(lo+1n<hi){let m=(lo+hi)/2n;if(m*m<=n)lo=m;else hi=m}return lo}
const sqrt=a=>{let x=isqrt(a[0]*B),y=isqrt(a[1]*B);return[x,y+(y*y<a[1]*B?1n:0n)]};
function atan(n,K){let s=Z;for(let k=0;k<K;k++)s=plus(s,q(k%2?-1:1,BigInt(2*k+1)*BigInt(n)**BigInt(2*k+1)));return plus(s,[0n,q(1n,BigInt(2*K+1)*BigInt(n)**BigInt(2*K+1))[1]])}
let pi=sub(scale(atan(5,90),16),scale(atan(239,32),4)),rp=sqrt(pi);
function expt(t){if(t<0n)throw Error("exp positive argument");let a=[t,t],k=0;while(a[1]>B/8n){a=scale(a,1,2);k++}let s=O,v=O;for(let j=1;j<=70;j++){v=scale(mul(v,a),-1,j);s=plus(s,v)}let rem=scale(mul(v,a),1,71);s[0]-=rem[1];while(k--)s=sq(s);return s}
let exp=a=>[expt(a[1])[0],expt(a[0])[1]],cache=new Map;
function boysPt(t){if(t===0n)return O;if(t>=70n*B){let z=div(rp,scale(sqrt([t,t]),2)),err=div(expt(t),[2n*t,2n*t]);return[z[0]-err[1],z[1]]}
let a=[t,t],v=O,s=O;for(let k=1;k<=330;k++){v=scale(mul(v,a),-1,k);s=plus(s,scale(v,1,2*k+1))}let err=scale(mul(v,a),1,331*663);s[0]-=err[1];return s}
function boys(a){if(a[0]<0n)throw Error("boys");let k=a.join(",");if(!cache.has(k))cache.set(k,[boysPt(a[1])[0],boysPt(a[0])[1]]);return cache.get(k)}
let R=parse(w.R),N=w.bas.length,m=w.C[0].length,bs=w.bas.map(x=>({a:parse(x.a),x:parse(x.x)})),C=w.C.map(row=>row.map(x=>q(x,w.Cden))),pairs=[],ix=Array.from({length:N},()=>[]);for(let i=0;i<N;i++)for(let j=i;j<N;j++){ix[i][j]=ix[j][i]=pairs.length;pairs.push([i,j])}
let P=pairs.map(([i,j])=>{let a=bs[i],b=bs[j],p=plus(a.a,b.a),r2=sq(sub(a.x,b.x)),mu=div(mul(a.a,b.a),p),x=div(plus(mul(a.a,a.x),mul(b.a,b.x)),p),t=mul(mu,r2),g=exp(t),s=div(g,mul(p,sqrt(p))),kin=mul(mul(mu,sub(q(3),scale(t,2))),s),v=scale(mul(div(g,mul(rp,p)),plus(scale(boys(mul(p,sq(x))),3),boys(mul(p,sq(sub(x,R)))))),-2);return {p,x,g,s,h:plus(kin,v)}});
let I=P.map((a,i)=>P.map((b,j)=>{if(j<i)return null;let p=plus(a.p,b.p),pq=mul(a.p,b.p),t=mul(div(pq,p),sq(sub(a.x,b.x)));return mul(div(scale(mul(a.g,b.g),2),mul(rp,mul(pq,sqrt(p)))),boys(t))}));for(let i=0;i<I.length;i++)for(let j=0;j<i;j++)I[i][j]=I[j][i];
let mp=[],mi=Array.from({length:m},()=>[]);for(let a=0;a<m;a++)for(let b=a;b<m;b++){mi[a][b]=mi[b][a]=mp.length;mp.push([a,b])}
// Independently assemble each orbital pair by traversing all ordered primitive indices.
let A=mp.map(([a,b])=>{let v=pairs.map(()=>Z);for(let i=0;i<N;i++)for(let j=0;j<N;j++)v[ix[i][j]]=plus(v[ix[i][j]],mul(C[i][a],C[j][b]));return v});
let S=A.map(v=>sum(v.map((x,i)=>mul(x,P[i].s)))),H=A.map(v=>sum(v.map((x,i)=>mul(x,P[i].h))));
let U=I.map(row=>A.map(a=>sum(row.map((x,i)=>mul(x,a[i]))))),J=A.map(a=>A.map((_,j)=>sum(a.map((x,i)=>mul(x,U[i][j])))));
let s=(i,j)=>S[mi[i][j]],h=(i,j)=>H[mi[i][j]],eri=(a,b,c,d)=>J[mi[a][b]][mi[c][d]],perm=[[0,1,1],[1,0,-1]];
function wedge(a,b){let X=[0,a],Y=[0,b],over=Z,energy=Z,den=Array.from({length:2},()=>[Z,Z]);for(let [i,j,p] of perm)for(let [k,l,t] of perm){let z=p*t,u=s(X[i],Y[k]),v=s(X[j],Y[l]);over=plus(over,scale(mul(u,v),z,2));energy=plus(energy,scale(plus(plus(mul(h(X[i],Y[k]),v),mul(u,h(X[j],Y[l]))),eri(X[i],Y[k],X[j],Y[l])),z,2));den[i][k]=plus(den[i][k],scale(v,z,2));den[j][l]=plus(den[j][l],scale(u,z,2))}return{over,energy,den,X,Y}}
let W=Array.from({length:m},(_,a)=>Array.from({length:m},(_,b)=>a&&b?wedge(a,b):null)),weights=w.w.map(x=>q(x,w.wden)),nu=div(q(3),R),norm=Z,num=Z,T=0;
// All ordered CI pairs, no unordered factor of two.
for(let i=0;i<weights.length;i++)for(let j=0;j<weights.length;j++){let[a,b]=w.states[i],[c,d]=w.states[j],x=W[a][c],y=W[b][d],g=mul(x.over,y.over),energy=plus(plus(mul(x.energy,y.over),mul(y.energy,x.over)),mul(nu,g));for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let k=0;k<2;k++)for(let l=0;l<2;l++)energy=plus(energy,mul(mul(x.den[i][j],y.den[k][l]),eri(x.X[i],x.Y[j],y.X[k],y.Y[l])));let z=mul(weights[i],weights[j]);norm=plus(norm,mul(z,g));num=plus(num,mul(z,energy));T++}
if(norm[0]<=0n)throw Error("norm");let E=div(num,norm);return{N,m,T,cache:cache.size,norm:norm.map(String),num:num.map(String),E:E.map(String),Elo:String(fl(E[0]*D,B)),Ehi:String(ce(E[1]*D,B))}
}