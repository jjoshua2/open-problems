function audit(src,anc,out){
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function q(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]}
function P(x){x=String(x);if(x.includes('/'))return q(...x.split('/'));if(x.includes('.')){let [a,b]=x.split('.');return q(BigInt((a||"0")+b),10n**BigInt(b.length))}return q(x)}
const A=(x,y)=>q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),S=(x,y)=>A(x,[-y[0],y[1]]),M=(x,y)=>q(x[0]*y[0],x[1]*y[1]),D=(x,y)=>q(x[0]*y[1],x[1]*y[0]),C=(x,y)=>x[0]*y[1]-y[0]*x[1],sq=x=>M(x,x),sum=v=>v.reduce(A,q(0)),max=(x,y)=>C(x,y)>0n?x:y,min=(x,y)=>C(x,y)<0n?x:y,ok=(x,m)=>{if(!x)throw Error(m)},le=(x,y,m)=>ok(C(x,y)<=0n,m),z=q(0),one=q(1),cache=new Map;
const scale=10n**45n;
function round(x,up){let a=x[0]*scale,b=x[1];if(a<0n)throw Error("positive rounding");return q((a+(up?b-1n:0n))/b,scale)}
function expm(x){let key=x.join('/');if(cache.has(key))return cache.get(key);let k=0;while(C(x,q(1,2))>0n){x=D(x,q(2));k++}let t=one,s=one,lo;for(let i=1;i<=48;i++){t=M(t,D(x,q(i)));s=i%2?S(s,t):A(s,t);if(i===47)lo=round(s,false)}let hi=round(s,true);while(k--){lo=round(sq(lo),false);hi=round(sq(hi),true)}let o=[lo,hi];cache.set(key,o);return o}
function cut(h,s,B,n){let lo=expm(M(q(2*B),s))[0],hi=expm(M(q(2),M(h,s)))[1],th=D(S(one,hi),A(one,hi));return M(lo,n===1?th:sq(th))}
let tileCache=new Map,checks=0,strict=0,groups={};
function trial(h,L,t){let key=[h.join('/'),L,t.k].join();if(tileCache.has(key))return tileCache.get(key);let k=t.k,n=k*k,d=1<<n,edges=[];for(let i=0;i<n;i++){if(i%k+1<k)edges.push((1<<i)|(1<<(i+1)));if(i+k<n)edges.push((1<<i)|(1<<(i+k)))}let pop=i=>i.toString(2).replace(/0/g,'').length;const shift=h[0]*BigInt(n)+h[1]*BigInt(edges.length);
let v=Array(d).fill(0n);v[0]=1n;for(let step=0;step<42;step++){let next=Array(d).fill(0n);for(let i=0;i<d;i++)if(v[i]){next[i]+=(shift+h[0]*BigInt(n-2*pop(i)))*v[i];for(let e of edges)next[i^e]+=h[1]*v[i]}v=next}
let norm=0n,num=0n;for(let i=0;i<d;i++){norm+=v[i]*v[i];num-=h[0]*BigInt(n-2*pop(i))*v[i]*v[i];for(let e of edges)num-=h[1]*v[i]*v[i^e]}
ok(norm.toString()===t.norm&&C(q(num,norm*h[1]),P(t.tile))===0n,'tile exact reversal');
let m=Math.floor(L/k),r=m*k,nd=Math.floor(r*(L-r)/2)+Math.floor((L-r)*L/2),ns=L*L-n*m*m-2*nd;ok(t.nt===m*m&&t.nd===nd&&t.sing===ns,'tile literal cover');
let rad=A(one,M(q(4),sq(h))),want=D(S(S(M(q(m*m),P(t.tile)),M(q(ns),h)),M(q(L*L),P(t.upper))),q(nd||1)); // target bound only when nd>0
if(nd&&C(want,z)>0n)le(sq(want),rad,'dimer radical upper');
tileCache.set(key,true);return true}
for(let r of out.rows){let h=P(r.h),T=P(r.T),w=P(r.B_per_site),x=P(r.x),p=P(r.pair_sum_per_site),EL=P(r.EL),EU=P(r.EU),N=r.N==="inf"?1:r.N,L=Math.round(Math.sqrt(N)),op=r.id.includes('_O_'),n=op?N:1,def=op?4*L:0;
let counts={},pair={};if(op){for(let i=0;i<N;i++){let u=i%L,v=(i-u)/L,deg=(u>0?1:0)+(u+1<L?1:0)+(v>0?1:0)+(v+1<L?1:0);counts[deg]=(counts[deg]||0)+1;for(let j of [u+1<L?i+1:-1,v+1<L?i+L:-1])if(j>=0){let u2=j%L,v2=(j-u2)/L,d2=(u2>0?1:0)+(u2+1<L?1:0)+(v2>0?1:0)+(v2+1<L?1:0),B=deg+d2-1;pair[B]=(pair[B]||0)+1}}}else{counts={4:1};pair={7:2}}
let Xc=z,Pc=z;for(let [arr,k,cs]of [[r.cut_site,1,counts],[r.cut_pair,2,pair]])for(let a of arr){let B=k===1?a.degree:a.touching;ok(cs[B]===a.count,'geometry');let s=P(a.s);le(s,D(one,T),'slice');let v=cut(h,s,B,k);le(P(a.lower),v,'slice directed');if(k===1)Xc=A(Xc,M(q(a.count,n),v));else Pc=A(Pc,M(q(a.count,n),v))}
let energy=S([-EU[0],EU[1]],M(T,P('.693148'))),xe=max(z,D(S(energy,w),h)),best=max(Xc,xe);if(!op&&C(energy,w)>0n){let root=S(A(sq(w),sq(h)),sq(energy)),left=S(M(h,energy),M(A(sq(w),sq(h)),P(r.x_circle)));ok(C(left,z)>=0n,'circle sign');le(M(sq(w),root),sq(left),'circle square');best=max(best,P(r.x_circle))}
let sec=z;if(op)for(let [id,v]of Object.entries(anc.lower)){if(!id.startsWith('TFIsing/square_'+N+'_O_'))continue;let hp=P(id.split('_').pop());if(C(hp,h)<0n)sec=max(sec,D(S(S(P(v),M(T,P('.693148'))),EU),S(h,hp)))}best=max(best,sec);le(x,best,'x floor');
let comm=max(z,S(S(M(q(4),x),q(def,n)),w));le(p,max(Pc,comm),'p floor');let F=M(M(q(4),h),x),AA=min(A(h,M(q(2),w)),S(M(q(-2),EL),M(h,x))),scale16=M(q(16),sq(h)),local=M(scale16,AA),uniform=M(scale16,S(AA,M(q(2),p))),checker=M(scale16,A(AA,M(q(2),w))),norm=M(scale16,A(h,M(q(2),w)));
le(P(r.F_lower),F,'F');for(let [v,s]of [[local,'M3_mean_local_upper'],[uniform,'M3_uniform_upper'],[checker,'M3_checker_upper'],[norm,'M3_norm_comparator']])le(v,P(r[s]),s);
for(let [v,s]of [[local,'QFI_local_mean_lower'],[uniform,'QFI_uniform_per_site_lower'],[checker,'QFI_checker_per_site_lower'],[norm,'QFI_uniform_norm_comparator']]){let lhs=M(sq(P(r[s])),A(sq(T),D(v,M(q(4),F))));le(lhs,sq(F),s)}
let wy=P(r.WY_uniform_per_site_lower);le(M(M(q(64),sq(wy)),A(sq(T),D(uniform,M(q(16),F)))),sq(F),'WY');
let ratio=max(Pc,max(z,S(q(4),D(A(q(def,n),w),x))));le(P(r.normalized_second_moment_checker_minus_uniform_lower),M(M(q(16),h),ratio),'gap');
le(M(q(500),M(sq(M(M(q(4),h),A(h,q(4)))),A(h,q(4)))),P(r.M5_uniform_upper),'M5');
if(r.tile){for(let t of r.tile.all)trial(h,L,t);let chosen=r.tile.all.find(t=>t.k===r.tile.k);le(P(chosen.upper),EU,'chosen tile upper (if active)')}
if(C(P(r.QFI_uniform_per_site_lower),q(4))>0n){strict++;groups[r.id]=(groups[r.id]||0)+1}checks++}
return{checks,strict,groups,tiles:tileCache.size}}
function pauliAudit(){
const mul=(a,b)=>{let o=new Map;for(let [k,v]of a)for(let [l,w]of b){let x=k%16,z=k>>4,X=l%16,Z=l>>4,n=(x^X)+16*(z^Z),par=(z&X).toString(2).replace(/0/g,'').length%2;o.set(n,(o.get(n)||0)+(par?-1:1)*v*w)}return o};
const plus=(...arr)=>{let m=new Map;for(let a of arr)for(let[k,v]of a)m.set(k,(m.get(k)||0)+v);return m},scale=(a,c)=>new Map([...a].map(([k,v])=>[k,c*v])),comm=(a,b)=>plus(mul(a,b),scale(mul(b,a),-1)),X=i=>new Map([[1<<i,1]]),Z=i=>new Map([[16<<i,1]]),same=(a,b)=>[...plus(a,scale(b,-1)).values()].every(v=>v===0);
let modes=0,local=0;
for(let edges of [[[0,1],[1,2],[2,3]],[[0,1],[1,2],[2,3],[3,0]],[[0,1],[0,2],[0,3]]])for(let h of [1,3,4]){
let sites=[0,1,2,3],H=scale(plus(...sites.map(i=>scale(X(i),h)),...edges.map(([i,j])=>mul(Z(i),Z(j)))),-1);
for(let f of [...Array.from({length:16},(_,k)=>sites.map(i=>k&(1<<i)?-1:1)),...sites.map(j=>sites.map(i=>i===j?1:0))]){
let a=plus(...sites.map(i=>scale(Z(i),f[i]))),R=comm(H,a),F=comm(a,R),M3=scale(comm(R,comm(H,R)),-1),B=comm(H,R);
let wantF=plus(...sites.map(i=>scale(X(i),4*h*f[i]**2))),want3=scale(plus(...sites.map(i=>scale(X(i),h*f[i]**2)),...edges.map(([i,j])=>scale(mul(Z(i),Z(j)),f[i]**2+f[j]**2)),...edges.map(([i,j])=>scale(mul(X(i),X(j)),-2*f[i]*f[j]))),16*h*h),wantB=scale(plus(...sites.map(i=>scale(Z(i),h*f[i])),...edges.flatMap(([i,j])=>[scale(mul(X(i),Z(j)),-f[i]),scale(mul(X(j),Z(i)),-f[j])])),4*h);
if(!same(F,wantF)||!same(M3,want3)||!same(B,wantB))throw Error('Pauli mismatch');if(f.includes(0))local++;else modes++;
}}
return{modes,local}}
