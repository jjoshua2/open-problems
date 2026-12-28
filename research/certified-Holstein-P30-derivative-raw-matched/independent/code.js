function p30Peer(prop,oldQ,authRows){
const X=10n**65n,G=114891252931n,K=1600000000000n,K2=K*K,K4=K2*K2,D=2n*K4,T=10n**12n;
const F=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),U=(a,b)=>-F(-a,b);
let cache=new Map;
function exp(d2){if(cache.has(d2))return cache.get(d2);let n=G*G*BigInt(d2),d=2n*K2,m=0;while(4n*n>d){d*=2n;m++}let tl=X,th=X,sl=X,sh=X;for(let j=1n;j<=100n;j++){tl=F(tl*n,d*j);th=U(th*n,d*j);sl+=tl;sh+=th}let first=U(th*n,d*101n);sh+=U(first*4n,3n);let lo=F(X*X,sh),hi=U(X*X,sl);for(let i=0;i<m;i++){lo=F(lo*lo,X);hi=U(hi*hi,X)}cache.set(d2,[lo,hi]);return [lo,hi]}
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n),zero=Array(30).fill(0n),vec=a=>a.map(BigInt);
function calc(a,b,h){let p=vec(a.p),q=vec(b.p),u=a.u?vec(a.u):null,v=b.u?vec(b.u):null;let shift=x=>x.map((_,i)=>x[(i+h+30)%30]);q=shift(q);if(v)v=shift(v);let d=p.map((x,i)=>x-q[i]),d2=Number(dot(d,d)),du=u?-G*dot(d,u)*K:K2,dv=v?G*dot(d,v)*K:K2;
let s=u&&v?(du*dv/K2+dot(u,v)*K2):u?du:v?dv:K2;
if(h)return[d2,s,0n];
// b_i|beta,v> = beta_i|beta,v> + v_i|beta>; separate direct matrix elements.
let C=G*G*dot(p,q)*s,lin=16n*G*G*(p[0]+q[0])*s;
if(u){C+=G*K*dot(u,q)*dv;lin+=16n*G*K*u[0]*dv}
if(v){C+=G*K*dot(p,v)*du;lin+=16n*G*K*v[0]*du}
if(u&&v)C+=K4*dot(u,v);
return[d2,s,C-2n*lin]}
function add(z,c,e){let [lo,hi]=e;z[0]+=c*(c>=0n?lo:hi);z[1]+=c*(c>=0n?hi:lo)}
function arm(o){let N=[0n,0n],H=[0n,0n],pairs=0,entries=0,checks=0;for(let i=0;i<o.B.length;i++)for(let j=0;j<o.B.length;j++){let a=o.B[i],b=o.B[j],qi=BigInt(o.q[i])*BigInt(o.q[j]),z=calc(a,b,0),l=calc(a,b,-1),r=calc(a,b,1);let z2=calc(b,a,0),l2=calc(b,a,1);if(z.some((x,k)=>x!==z2[k])||l.some((x,k)=>x!==l2[k]))throw Error("sym");checks+=2;add(N,qi*z[1],exp(z[0]));add(H,qi*z[2],exp(z[0]));add(H,-2n*K2*qi*l[1],exp(l[0]));add(H,-2n*K2*qi*r[1],exp(r[0]));pairs++;entries+=3}if(N[0]<=0n||H[1]>=0n)throw Error("sign");return{N:N.map(String),H:H.map(String),L:String(F(H[0]*K2*T,D*N[0])),U:String(U(H[1]*K2*T,D*N[1])),pairs,entries,checks}}
let seeds=oldQ.q.map((q,i)=>[Math.abs(q),i]).sort((a,b)=>b[0]-a[0]||a[1]-b[1]).slice(0,8).map(x=>x[1]);if(seeds.join()!=prop.seeds.join())throw Error("seed");
for(let i=0;i<152;i++)for(let B of [prop.der.B,prop.raw.B])if(B[i].u||B[i].p.some((x,j)=>x!==4*oldQ.p[i][j]))throw Error("old basis");
let idx=152;for(let i of seeds)for(let h of [-3,-2,-1,1,2,3]){let a=prop.der.B[idx],b=prop.raw.B[idx],u=Array(30).fill(0);u[0]=-1;u[(h+30)%30]=1;if(a.u.join()!=u.join()||a.p.some((x,j)=>x!==4*oldQ.p[i][j])||b.u||b.p.some((x,j)=>x!==a.p[j]+u[j]))throw Error("direction "+idx);idx++}
let der=arm(prop.der),raw=arm(prop.raw),auth=new Map(authRows.exps.map(([k,l,h])=>[k,[BigInt(l),BigInt(h)]])),contain=0;for(let [k,[lo,hi]]of cache){let [L,H]=auth.get(k);if(L*10n**20n>lo||H*10n**20n<hi)throw Error("author exp");contain++}
return{prior:arm({B:oldQ.p.map(p=>({p:p.map(x=>4*x),u:null})),q:oldQ.q}),der,raw,contain,seeds,scale:String(X),normden:String(K2),Hden:String(D),nonzero:[prop.der.q.filter(x=>x!==0).length,prop.raw.q.filter(x=>x!==0).length]}}
