function hhe(q){
const gcd=(x,y)=>{if(x<0n)x=-x;if(y<0n)y=-y;while(y){let z=x%y;x=y;y=z}return x},Q=(x,y=1n)=>{x=BigInt(x);y=BigInt(y);if(y===0n)throw Error("zero denominator");if(y<0n){x=-x;y=-y}let g=gcd(x,y);return[x/g,y/g]},A=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),M=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),S=(x,y)=>A(x,Q(-y[0],y[1])),D=(x,y)=>Q(x[0]*y[1],x[1]*y[0]),cmp=(x,y)=>x[0]*y[1]-y[0]*x[1],sum=a=>a.reduce(A,Q(0)),T=10n**12n,fl=(a,b)=>a<0n?-((-a+b-1n)/b):a/b,C=(x,k,d=1)=>M(x,Q(k,d));
const zero=Q(0),one=Q(1);
const p=Q(9,5),R=Q(1829,1250),alpha=Q(18,5);
const add=(P,Qp)=>{let Z={...P};for(let [k,v] of Object.entries(Qp))Z[k]=A(Z[k]||zero,v);return Z;};
const scale=(P,c)=>Object.fromEntries(Object.entries(P).map(([k,v])=>[k,M(v,c)]));
const poly=(i,j,c=one)=>({[i+","+j]:c}),mul=(P,Qp)=>{let Z={};for(let [k,u]of Object.entries(P)){let[i,j]=k.split(",").map(Number);for(let[l,v]of Object.entries(Qp)){let[a,b]=l.split(",").map(Number),z=(i+a)+","+(j+b);Z[z]=A(Z[z]||zero,M(u,v));}}return Z;};
const pow=(P,n)=>{let a=poly(0,0);for(let i=0;i<n;i++)a=mul(a,P);return a};
const derivative=(P,k)=>{let z={};for(let [key,v]of Object.entries(P)){let[i,j]=key.split(",").map(Number),n=k===0?i:j;if(n)z[(i-(k===0?1:0))+","+(j-(k===1?1:0))]=C(v,n)}return z};
const x=poly(1,0),eta=poly(0,1),I=poly(0,0),xi=add(x,I);
let lag=[I,add(I,scale(x,Q(-18,5)))];for(let n=1;n<3;n++)lag.push(scale(add(mul(add(poly(0,0,Q(2*n+1)),scale(x,Q(-18,5))),lag[n]),scale(lag[n-1],Q(-n))),Q(1,n+1)));
let leg=[I,eta];for(let n=1;n<6;n++)leg.push(scale(add(scale(mul(eta,leg[n]),Q(2*n+1)),scale(leg[n-1],Q(-n))),Q(1,n+1)));
if(q.length!==28||q.every(x=>x===0))throw Error("trial");
let P={};for(let i=0;i<4;i++)for(let j=0;j<7;j++)P=add(P,scale(mul(lag[i],leg[j]),Q(q[i*7+j])));
let dxi=add(derivative(P,0),scale(P,Q(-9,5))),deta=derivative(P,1);
let radial=[D(one,alpha)];for(let j=1;j<30;j++)radial.push(C(D(radial[j-1],alpha),j));
function int(P){let v=zero;for(let [k,c] of Object.entries(P)){let[i,j]=k.split(",").map(Number);if(j%2===0)v=A(v,M(c,C(radial[i],2,j+1)))}return v;}
let W=add(pow(xi,2),scale(pow(eta,2),Q(-1))),P2=pow(P,2),measure=mul(W,P2),norm=int(measure);
let kin=M(D(Q(2),M(R,R)),int(add(mul(add(pow(xi,2),scale(I,Q(-1))),pow(dxi,2)),mul(add(I,scale(pow(eta,2),Q(-1))),pow(deta,2))))),pot=M(D(Q(-2),R),int(mul(add(scale(xi,Q(3)),scale(eta,Q(-1))),P2))),E=D(A(kin,pot),norm);
let fac=C(M(R,R),1,4),r2raw=scale(add(add(pow(xi,2),pow(eta,2)),scale(I,Q(-1))),fac),z=scale(mul(xi,eta),C(R,1,2));
const expect=P=>D(int(mul(P,measure)),norm);let mu=expect(z),zc=add(z,scale(I,Q(-mu[0],mu[1]))),r2=add(add(r2raw,scale(z,C(mu,-2))),scale(I,M(mu,mu)));if(expect(zc)[0]!==0n)throw Error("centering");
let mom=[1,2,3].map(n=>expect(pow(r2,n))),zz=[expect(pow(zc,2)),expect(mul(pow(zc,2),r2))],z3=expect(pow(zc,3)),arz=expect(mul(r2,zc)),tx=C(S(arz,z3),1,2),xy=[C(S(mom[0],zz[0]),1,2),C(S(mom[1],zz[1]),1,2)];
let a=mom[0],b=mom[1],c=mom[2],trace2=A(C(M(xy[0],xy[0]),2),M(zz[0],zz[0])),trace4=A(C(M(xy[0],xy[1]),2),M(zz[0],zz[1])),T3=A(M(z3,z3),C(M(tx,tx),6));
let EX=[C(a,2),sum([C(b,2),C(M(a,a),2),C(trace2,4)]),sum([C(c,2),C(M(a,b),6),C(trace4,24),C(M(arz,arz),-12),C(T3,-8)])];
let V=sum([EX[1],C(EX[0],-8),Q(16)]),K=sum([EX[2],C(EX[1],-4),C(EX[0],-16),Q(64)]),correction=D(M(V,V),C(K,8)),mean=S(A(Q(2),C(S(EX[0],Q(4)),1,4)),correction);
const h0=Q(-2713753,1000000),h1=Q(-279,200),G=S(h1,h0);if(cmp(E,h0)<0n||cmp(E,h1)>=0n||cmp(norm,zero)<=0n)throw Error("trial interval");
const fi=g=>{let x=S(one,D(S(E,h0),g));if(cmp(x,zero)<=0n||cmp(x,one)>0n)throw Error("fidelity");return M(x,x)};
const Cstar=Q(fl(mean[1]*T,mean[0]),T);if(cmp(M(Cstar,mean),one)>0n||cmp(M(A(Cstar,Q(1,T)),mean),one)<=0n)throw Error("inverse reserve directional");
function invSqrt(z){let lo=0n,hi=4n*T;while(hi-lo>1n){let m=(lo+hi)/2n,y=Q(m,T);if(cmp(M(M(y,y),z),one)<=0n)lo=m;else hi=m}return Q(lo,T)}const rms=invSqrt(EX[0]),uncentered=invSqrt(C(expect(r2raw),2));
function check(g,c){let fid=fi(g);const determinant=w=>A(S(M(M(g,c),fid),M(w,A(g,c))),M(w,w));let lo=0n,hi=(cmp(g,c)<0n?fl(g[0]*T,g[1]):fl(c[0]*T,c[1]))+1n;while(hi-lo>1n){let m=(hi+lo)/2n,w=Q(m,T);if(cmp(w,g)<=0n&&cmp(w,c)<=0n&&cmp(determinant(w),zero)>=0n&&cmp(S(A(g,c),C(w,2)),zero)>0n)lo=m;else hi=m;}let w=Q(lo,T),total=sum([C(h0,2),D(Q(2),R),w]);if(cmp(determinant(w),zero)<0n||cmp(determinant(Q(hi,T)),zero)>=0n)throw Error("Schur grid");return {G:g.join("/"),fid:fid.join("/"),reserve:w.join("/"),det:determinant(w).join("/"),next:determinant(Q(hi,T)).join("/"),total:total.join("/"),outward12:String(fl(total[0]*T,total[1]))};}
let results={rms:check(G,rms),tangent:check(G,Cstar),uncenteredControl:check(G,uncentered)};
return {P:Object.entries(P).filter(([k,v])=>v[0]!==0n).map(([k,v])=>[k,v.join("/")]),norm:norm.join("/"),kin:kin.join("/"),pot:pot.join("/"),E:E.join("/"),mu:mu.join('/'),rawR2:expect(r2raw).join('/'),mom:[...mom,...zz,z3,arz,tx].map(x=>x.join('/')),EX:EX.map(x=>x.join("/")),correction:correction.join("/"),mean:mean.join("/"),rms:rms.join("/"),c:Cstar.join("/"),results,pole:sum([h0,h1,D(Q(2),R)]).join("/")};
}
const fs=require('node:fs'),crypto=require('node:crypto');let b=fs.readFileSync(process.argv[2]||'author-rows.json');if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!=='75df4dd8b3bf068cd3229d8f84a43260dd130cfa')throw Error('pin');console.log(JSON.stringify(hhe(JSON.parse(b).q),null,2));
