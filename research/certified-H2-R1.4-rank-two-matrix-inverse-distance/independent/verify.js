function independent(q){
const gcd=(x,y)=>{if(x<0n)x=-x;if(y<0n)y=-y;while(y){let z=x%y;x=y;y=z}return x},Q=(x,y=1n)=>{x=BigInt(x);y=BigInt(y);if(y===0n)throw Error("zero denominator");if(y<0n){x=-x;y=-y}let g=gcd(x,y);return[x/g,y/g]},A=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),M=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),S=(x,y)=>A(x,Q(-y[0],y[1])),D=(x,y)=>Q(x[0]*y[1],x[1]*y[0]),cmp=(x,y)=>x[0]*y[1]-y[0]*x[1],sum=a=>a.reduce(A,Q(0)),T=10n**12n,fl=(a,b)=>a<0n?-((-a+b-1n)/b):a/b,C=(x,k,d=1)=>M(x,Q(k,d));
const zero=Q(0),one=Q(1);
const p=Q(6,5),R=Q(7,5),alpha=Q(12,5);
const add=(P,Qp)=>{let Z={...P};for(let [k,v] of Object.entries(Qp))Z[k]=A(Z[k]||zero,v);return Z;};
const scale=(P,c)=>Object.fromEntries(Object.entries(P).map(([k,v])=>[k,M(v,c)]));
const poly=(i,j,c=one)=>({[i+","+j]:c}),mul=(P,Qp)=>{let Z={};for(let [k,u]of Object.entries(P)){let[i,j]=k.split(",").map(Number);for(let[l,v]of Object.entries(Qp)){let[a,b]=l.split(",").map(Number),z=(i+a)+","+(j+b);Z[z]=A(Z[z]||zero,M(u,v));}}return Z;};
const pow=(P,n)=>{let a=poly(0,0);for(let i=0;i<n;i++)a=mul(a,P);return a};
const derivative=(P,k)=>{let z={};for(let [key,v]of Object.entries(P)){let[i,j]=key.split(",").map(Number),n=k===0?i:j;if(n)z[(i-(k===0?1:0))+","+(j-(k===1?1:0))]=C(v,n)}return z};
const x=poly(1,0),eta=poly(0,1),I=poly(0,0),xi=add(x,I);
let lag=[I,add(I,scale(x,Q(-12,5)))];for(let n=1;n<3;n++)lag.push(scale(add(mul(add(poly(0,0,Q(2*n+1)),scale(x,Q(-12,5))),lag[n]),scale(lag[n-1],Q(-n))),Q(1,n+1)));
let leg=[I,eta];for(let n=1;n<6;n++)leg.push(scale(add(scale(mul(eta,leg[n]),Q(2*n+1)),scale(leg[n-1],Q(-n))),Q(1,n+1)));
if(q.length!==16||q.every(x=>x===0))throw Error("trial");
let P={};for(let i=0;i<4;i++)for(let j=0;j<4;j++)P=add(P,scale(mul(lag[i],leg[2*j]),Q(q[i*4+j])));
let dxi=add(derivative(P,0),scale(P,Q(-6,5))),deta=derivative(P,1);
let radial=[D(one,alpha)];for(let j=1;j<30;j++)radial.push(C(D(radial[j-1],alpha),j));
function int(P){let v=zero;for(let [k,c] of Object.entries(P)){let[i,j]=k.split(",").map(Number);if(j%2===0)v=A(v,M(c,C(radial[i],2,j+1)))}return v;}
let W=add(pow(xi,2),scale(pow(eta,2),Q(-1))),P2=pow(P,2),measure=mul(W,P2),norm=int(measure);
let kin=C(int(add(mul(add(pow(xi,2),scale(I,Q(-1))),pow(dxi,2)),mul(add(I,scale(pow(eta,2),Q(-1))),pow(deta,2)))),50,49),pot=C(int(mul(xi,P2)),-20,7),E=D(A(kin,pot),norm);
let r2=scale(add(add(pow(xi,2),pow(eta,2)),scale(I,Q(-1))),Q(49,100)),z2=scale(mul(pow(xi,2),pow(eta,2)),Q(49,100));
const expect=P=>D(int(mul(P,measure)),norm),mom=[1,2,3].map(n=>expect(pow(r2,n))),zz=[expect(z2),expect(mul(z2,r2))],xy=[C(S(mom[0],zz[0]),1,2),C(S(mom[1],zz[1]),1,2)];
let a=mom[0],b=mom[1],c=mom[2],trace2=A(C(M(xy[0],xy[0]),2),M(zz[0],zz[0])),trace4=A(C(M(xy[0],xy[1]),2),M(zz[0],zz[1]));
let EX=[C(a,2),sum([C(b,2),C(M(a,a),2),C(trace2,4)]),sum([C(c,2),C(M(a,b),6),C(trace4,24)])];
let V=sum([EX[1],C(EX[0],-8),Q(16)]),K=sum([EX[2],C(EX[1],-4),C(EX[0],-16),Q(64)]),correction=D(M(V,V),C(K,8)),mean=S(A(Q(2),C(S(EX[0],Q(4)),1,4)),correction);
const h0=Q(-12842693,10000000),h1=Q(-123,200),pole=Q(-1,2),G=S(pole,h0),G0=S(h1,h0);if(cmp(E,h0)<0n||cmp(E,h1)>=0n||cmp(norm,zero)<=0n)throw Error("trial interval");if(cmp(C(G0,2),G)<0n)throw Error("odd sector");
const fi=g=>{let x=S(one,D(S(E,h0),g));if(cmp(x,zero)<=0n||cmp(x,one)>0n)throw Error("fidelity");return M(x,x)};
const Cstar=Q(fl(mean[1]*T,mean[0]),T);if(cmp(M(Cstar,mean),one)>0n||cmp(M(A(Cstar,Q(1,T)),mean),one)<=0n)throw Error("inverse reserve directional");
let lo=0n,hi=2n*T;while(hi-lo>1n){let m=(lo+hi)/2n,y=Q(m,T);if(cmp(M(M(y,y),EX[0]),one)<=0n)lo=m;else hi=m}const rms=Q(lo,T);
function check(g,c){let fid=fi(g);const determinant=w=>A(S(M(M(g,c),fid),M(w,A(g,c))),M(w,w));let lo=0n,hi=(cmp(g,c)<0n?fl(g[0]*T,g[1]):fl(c[0]*T,c[1]))+1n;while(hi-lo>1n){let m=(hi+lo)/2n,w=Q(m,T);if(cmp(w,g)<=0n&&cmp(w,c)<=0n&&cmp(determinant(w),zero)>=0n&&cmp(S(A(g,c),C(w,2)),zero)>0n)lo=m;else hi=m;}let w=Q(lo,T),total=sum([C(h0,2),Q(5,7),w]);if(cmp(determinant(w),zero)<0n||cmp(determinant(Q(hi,T)),zero)>=0n)throw Error("Schur grid");return {G:g.join("/"),fid:fid.join("/"),reserve:w.join("/"),det:determinant(w).join("/"),next:determinant(Q(hi,T)).join("/"),total:total.join("/"),outward12:String(fl(total[0]*T,total[1]))};}
let results={rmsEven:check(G,rms),rmsUnrestricted:check(G0,rms),sharpEven:check(G,Cstar),sharpUnrestricted:check(G0,Cstar)};
return {P:Object.entries(P).filter(([k,v])=>v[0]!==0n).map(([k,v])=>[k,v.join("/")]),norm:norm.join("/"),kin:kin.join("/"),pot:pot.join("/"),E:E.join("/"),mom:mom.map(x=>x.join("/")),zMom:zz.map(x=>x.join("/")),EX:EX.map(x=>x.join("/")),correction:correction.join("/"),mean:mean.join("/"),rms:rms.join("/"),c:Cstar.join("/"),results,pole:sum([h0,pole,Q(5,7)]).join("/")};
}

function alternate(input){
const g=(a,b)=>b?g(b,a%b):a<0n?-a:a,Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error("zero denominator");let d=g(a,b);return[a/d,b/d]},P=s=>Q(...s.split("/")),A=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),N=a=>Q(-a[0],a[1]),S=(a,b)=>A(a,N(b)),M=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),D=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),C=(a,b)=>a[0]*b[1]-b[0]*a[1],T=10n**12n,zero=Q(0),one=Q(1),two=Q(2),str=a=>a.join("/"),floor=(a,b)=>a<0n?-((-a+b-1n)/b):a/b,assert=(x,m)=>{if(!x)throw Error(m)},sum=x=>x.reduce(A,zero),sq=x=>M(x,x);
function isqrt(n){if(n<0n)throw Error("negative sqrt");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
function bounds(x){let k=isqrt(x[0]*T*T/x[1]),l=Q(k,T),u=Q(k+1n,T);assert(C(sq(l),x)<=0n&&C(sq(u),x)>0n,"root bracket");return[l,u]}
const [a,b,c]=input.EX.map(P),v=S(b,sq(a)),j=S(A(c,M(a,sq(a))),M(two,M(a,b))),trace=A(a,D(j,v)),det=S(M(a,D(j,v)),v);
assert(a[0]>0n&&v[0]>0n&&det[0]>0n,"positive moments");
const h=Q(-12842693,10000000),G=Q(7842693,10000000),h1=Q(-123,200),e=P(input.E),eps=D(S(e,h),G),p=sq(S(one,eps));
assert(C(e,h)>=0n&&C(e,h1)<0n&&C(eps,one)<0n&&C(M(two,S(h1,h)),G)>=0n,"inherited domain/fidelity");
let[dlo,dhi]=bounds(det),slo=bounds(A(trace,M(two,dlo)))[0],shi=bounds(A(trace,M(two,dhi)))[1],loss=bounds(S(one,p))[1],err=M(G,loss);
const B=[D(A(a,dhi),slo),D(v,slo),D(A(j,M(dhi,v)),slo)],Bt=[D(A(a,Q(4)),Q(4)),D(v,Q(4)),D(A(j,M(Q(4),v)),Q(4))];
function trial(B){
const [u,t,z]=B,bd=S(M(u,z),sq(t));assert(u[0]>0n&&bd[0]>0n,"B SPD");
function verify(k){
 let w=Q(k,T),a=N(w),d=D(S(G,w),v);
 // Congruence by B of B^{-1}+diag(-w,(G-w)/v), no explicit inverse.
 let r=sum([u,M(a,sq(u)),M(d,sq(t))]),s=sum([t,M(a,M(u,t)),M(d,M(t,z))]),q=sum([z,M(a,sq(t)),M(d,sq(z))]),det=S(M(r,q),sq(s));
 return {m:[r,s,q].map(str),det:str(det),pass:r[0]>=0n&&q[0]>=0n&&det[0]>=0n&&C(w,G)<=0n}
}
let L=0n,H=floor(G[0]*T,G[1])+1n;assert(verify(L).pass&&!verify(H).pass,"endpoints");while(H-L>1n){let m=(L+H)>>1n;if(verify(m).pass)L=m;else H=m}
let w=Q(L,T),lower=sum([M(Q(2),h),Q(5,7),w,N(err)]),next=verify(H);
assert(verify(L).pass&&!next.pass,"adjacent");
return{B:B.map(str),detB:str(bd),w:str(w),current:verify(L),next,lower:str(lower),outward12:String(floor(lower[0]*T,lower[1]))}
}
return{moments:[a,b,c].map(str),variance:str(v),j:str(j),trace:str(trace),det:str(det),dlo:str(dlo),dhi:str(dhi),slo:str(slo),shi:str(shi),fidelity:str(p),loss:str(loss),err:str(err),selected:trial(B),control:trial(Bt)}
}
const fs=require('node:fs'),crypto=require('node:crypto');let b=fs.readFileSync(process.argv[2]);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!=='0254b6c07d4702f8033794771257a531b0500287')throw Error('input pin');let p=JSON.parse(b),f=independent(p.q);for(let k of ['norm','kin','pot','E','mom','zMom','EX'])if(JSON.stringify(f[k])!==JSON.stringify(p.refined[k]))throw Error(k);console.log(JSON.stringify({prior:f,new:alternate(f)},null,2));
