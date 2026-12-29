function verify(ref,author,base) {
const F=10n**60n,fl=(a,b)=>{if(b<0n)return fl(-a,-b);if(!b)throw Error("zero denom");return a>=0n?a/b:-((-a+b-1n)/b)},ce=(a,b)=>-fl(-a,b),rat=(n,d=1n)=>[fl(BigInt(n)*F,BigInt(d)),ce(BigInt(n)*F,BigInt(d))],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y)).sort((x,y)=>x<y?-1:x>y?1:0);return[fl(p[0],F),ce(p[3],F)]},div=(a,b)=>{if(b[0]<=0n)throw Error("div");let p=a.flatMap(x=>b.map(y=>[fl(x*F,y),ce(x*F,y)]));return[p.reduce((a,b)=>a<b[0]?a:b[0],p[0][0]),p.reduce((a,b)=>a>b[1]?a:b[1],p[0][1])]},sc=(a,n,d=1n)=>{n=BigInt(n);d=BigInt(d);return n>=0n?[fl(a[0]*n,d),ce(a[1]*n,d)]:[fl(a[1]*n,d),ce(a[0]*n,d)]},sum=a=>a.reduce(add,rat(0)),sq=a=>{let p=a.map(x=>x*x),l=a[0]<=0n&&a[1]>=0n?0n:p[0]<p[1]?p[0]:p[1],u=p[0]>p[1]?p[0]:p[1];return[fl(l,F),ce(u,F)]};
const Z=rat(0),O=rat(1),read=s=>{let a=s.split("."),x=a[0]||"0",n=a[1]||"";if(x[0]==="-")return rat(-BigInt(x.slice(1)+n),10n**BigInt(n.length));return rat(BigInt(x+n),10n**BigInt(n.length))},pow=(x,k)=>{let a=O;while(k--)a=mul(a,x);return a};
function isqrt(n){let l=0n,h=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(h-l>1n){let m=(l+h)/2n;if(m*m<=n)l=m;else h=m;}return l}
function root(x){if(x[0]<0n)throw Error("sqrt");let l=isqrt(x[0]*F),u=isqrt(x[1]*F);return[l,u*u===x[1]*F?u:u+1n]}
function atan(d){let a=Z;for(let k=0;k<=160;k++){let t=rat(1n,BigInt(2*k+1)*BigInt(d)**BigInt(2*k+1));a=k%2?sub(a,t):add(a,t);}let next=rat(1,323n*BigInt(d)**323n);return[a[0]-next[1],a[1]]}
const pi=add(sc(atan(3),8),sc(atan(7),4)),sqrtpi=root(pi);
function expPoint(x){if(x[0]<0n){if(x[1]<0n)throw Error("negative exp");x=[0n,x[1]]}if(x[0]>=180n*F)return[0n,1n];let k=0;while(x[1]>F/8n){x=[fl(x[0],2n),ce(x[1],2n)];k++}let a=O,t=O,l,h;for(let i=1;i<=80;i++){t=sc(mul(t,x),-1,i);a=add(a,t);if(i===79)l=a[0];if(i===80)h=a[1]}let v=[l,h];while(k--)v=sq(v);return v}
function expneg(x){if(x[1]<0n)throw Error('negative exp');let lo=x[0]<0n?0n:x[0],hi=x[1];return [expPoint([hi,hi])[0],expPoint([lo,lo])[1]]}
let bc=new Map;
function boys(x){if(x[0]<0n)throw Error("Boys x");if(!x[1])return[O,rat(1,3)];let key=x.join();if(bc.has(key))return bc.get(key);let f0,f1;
if(x[0]>=30n*F){let e=expneg(x),base=div(sqrtpi,sc(root(x),2)),t=div(e,sc(x,2)),ratio=div(O,sc(x,2)); // tail = t[1 - 1/(2x)+ ...], use rigorous alternating integration by parts
let ss=O,term=O,lower=Z,upper=O;for(let i=1;i<=16;i++){term=mul(term,sc(ratio,2*i-1));ss=i%2?sub(ss,term):add(ss,term);if(i===15)lower=[ss[0],ss[0]];if(i===16)upper=[ss[1],ss[1]];}
let tail=[mul(t,lower)[0],mul(t,upper)[1]];f0=sub(base,tail);f1=div(sub(f0,e),sc(x,2));
}else{let t=O,s0=O,s1=rat(1,3);for(let i=1;i<=280;i++){t=sc(mul(t,x),1,i);let a=sc(t,1,2*i+1),b=sc(t,1,2*i+3);s0=i%2?sub(s0,a):add(s0,a);s1=i%2?sub(s1,b):add(s1,b);if(t[1]<=2n&&BigInt(i)*F>x[1]){let next=sc(mul(t,x),1,i+1),a=sc(next,1,2*i+3),b=sc(next,1,2*i+5);f0=i%2?[s0[0],s0[1]+a[1]]:[s0[0]-a[1],s0[1]];f1=i%2?[s1[0],s1[1]+b[1]]:[s1[0]-b[1],s1[1]];break;}if(i===280)throw Error("Boys no tail")}}
if(f0[0]<=0n||f1[0]<=0n)throw Error("Boys sign");let r=[f0,f1];bc.set(key,r);return r}
const r=read("3.566669087504098"),origin=[Z,Z,Z],hc=[Z,Z,r],basis=[];
for(let x of [".02",".04",".08",".16",".32",".64","1.28","2.56"])basis.push([read(x),origin]);for(let x of [".04",".12",".36","1.08","3.24","9.72","29.16"])basis.push([read(x),hc]);basis.push([read(".16"),[Z,Z,read(".6")]],[read(".6"),[Z,Z,sub(r,read(".5"))]]);
for(let [ctr,a]of [[origin,read(".32")],[hc,read(".75")]])for(let [x,y]of [[".7","0"],["-.7","0"],["0",".7"],["0","-.7"]])basis.push([a,[read(x),read(y),ctr[2]]]);
for(let [i,[a,c]]of basis.entries()){if(a[0]!==BigInt(ref.orb[i].a[0])*10n**15n||c.some((x,k)=>x[0]!==BigInt(ref.orb[i].r[k][0])*10n**15n))throw Error("basis")}
const A=read("4.311678"),B=read("1.925689"),C=read("1.549498"),D=read("-2.083137"),channels=[[["5.377666","6.234064"],["1.408414","9.075931"]],[["1.379949","3.232724"],["0.862453","2.494079"]]].map(a=>a.map(e=>e.map(read))),dot=(x,y)=>sum(x.map((v,i)=>mul(v,y[i]))),norm=x=>sum(x.map(sq)),dist=(x,y)=>norm(x.map((v,i)=>sub(v,y[i]))),invsqrt3=x=>div(O,mul(x,root(x)));
const vscaleOld=(a,b)=>a.map(x=>mul(x,b));
function angularP(z,K,U,V,fac){let uu=norm(U),vv=norm(V);if(!uu[1]||!vv[1])return Z;let u=sc(root(uu),2),v=sc(root(vv),2),w=div(mul(u,v),sc(z,2)),ep=expneg(sub(K,div(sq(add(u,v)),sc(z,4)))),em=expneg(sub(K,div(sq(sub(u,v)),sc(z,4)))),diff=add(mul(sub(w,O),ep),mul(add(w,O),em)),ang=div(dot(U,V),mul(root(uu),root(vv)));return sc(mul(fac,mul(invsqrt3(z),mul(ang,div(diff,sc(sq(w),2))))),3)}
function primitive(i,j){
let [a,X]=basis[i],[b,Y]=basis[j],p=add(a,b),mu=div(mul(a,b),p),P=X.map((v,k)=>div(add(mul(a,v),mul(b,Y[k])),p)),d2=dist(X,Y),k=expneg(mul(mu,d2)),overlap=mul(k,invsqrt3(p)),T=mul(mul(mu,sub(rat(3),sc(mul(mu,d2),2))),overlap);
function local(beta,Q,radial=false){let z=add(p,beta),pp=P.map(x=>div(mul(p,x),z)),fac=mul(k,expneg(mul(div(mul(p,beta),z),norm(P)))),t=mul(z,dist(pp,Q)),[f0,f1]=boys(t),pref=div(sc(fac,2),mul(sqrtpi,z));return radial?mul(div(pref,z),add(f0,mul(t,sub(f0,f1)))):mul(pref,f0);}
let nh=neg(local(Z,hc)),l0=neg(local(Z,origin)),l1=local(A,origin),lr=mul(A,local(B,origin,true)),zC=add(p,C),gC=mul(D,mul(k,mul(expneg(mul(div(mul(p,C),zC),norm(P))),invsqrt3(zC))));
let X2=norm(X),Y2=norm(Y),u=sc(mul(a,root(X2)),2),v=sc(mul(b,root(Y2)),2),w=add(mul(a,X2),mul(b,Y2)),proj=Z,projP=Z;
for(let [G,Gc] of channels[0]){let z=add(p,G),t1=sub(w,div(sq(add(u,v)),sc(z,4))),t2=sub(w,div(sq(sub(u,v)),sc(z,4))),p0;if(X2[1]===0n||Y2[1]===0n)p0=mul(Gc,mul(expneg(t1),invsqrt3(z)));else p0=mul(Gc,div(sub(expneg(t1),expneg(t2)),mul(mul(u,v),root(z))));if(p0[0]<0n)throw Error("s projector");proj=add(proj,p0)}
for(let [Pexp,Pc]of channels[1])projP=add(projP,angularP(add(p,Pexp),w,vscaleOld(X,a),vscaleOld(Y,b),Pc));
return {i,j,p,P,k,S:overlap,h:sum([T,nh,l0,l1,lr,gC,proj,projP]),proj,projP};
}
let pair=[];for(let i=0;i<25;i++)for(let j=0;j<=i;j++)pair.push(primitive(i,j));

// independent prior ordered coefficient contraction for original 325 coordinates in all three frozen rays.
const tuples=p=>p.i===p.j?[[p.i,p.j]]:[[p.i,p.j],[p.j,p.i]],coeff=q=>{let m=Array.from({length:25},()=>Array(25).fill(0n));for(let [l,p]of pair.entries())m[p.i][p.j]=m[p.j][p.i]=BigInt(q[l])*(p.i===p.j?2n:1n);return m};
if(author.results.gem.q.length!==326||author.results.control.q.length!==326||ref.cq.length!==325)throw Error("rank");
let qs=[ref.cq,base.first.cq,base.continuation.cq,author.results.gem.q,author.results.control.q],Cs=qs.map(q=>coeff(q)),old=Cs.map(()=>({N:Z,H:Z})),eris=Array.from({length:325},()=>Array(325)),pairIndex=Array.from({length:25},()=>Array(25));pair.forEach((p,i)=>pairIndex[p.i][p.j]=pairIndex[p.j][p.i]=i);
let oldCount=0;
for(let a=0;a<pair.length;a++)for(let b=0;b<=a;b++){let p=pair[a],q=pair[b],z=add(p.p,q.p),t=mul(div(mul(p.p,q.p),z),dist(p.P,q.P)),eri=div(sc(mul(mul(p.k,q.k),boys(t)[0]),2),mul(mul(sqrtpi,mul(p.p,q.p)),root(z))),ov=mul(p.S,q.S),h= sum([mul(p.h,q.S),mul(p.S,q.h),eri,div(ov,r)]);eris[a][b]=eris[b][a]=eri;oldCount++;for(let[i,M]of Cs.entries()){let w=0n;for(let [j,k]of tuples(p))for(let [l,m]of tuples(q))w+=M[j][l]*M[k][m];if(a!==b)w*=2n;old[i].N=add(old[i].N,sc(ov,w));old[i].H=add(old[i].H,sc(h,w));}}
const inv32=x=>div(O,mul(x,root(x))),vadd=(a,b)=>a.map((x,i)=>add(x,b[i])),vsub=(a,b)=>a.map((x,i)=>sub(x,b[i])),vscale=(a,b)=>a.map(x=>mul(x,b)),iszero=a=>a.every(x=>x[0]===0n&&x[1]===0n);
let counts={primitive:0,projectorCross:0,projectorCorrelated:0,quadPanels:0,sCross:0,pCross:0,sCorr:0,pCorr:0},panelReceipts=[];
function orig(i,j){let[a,X]=basis[i],[b,Y]=basis[j];return{a,b,c:Z,u:vscale(X,a),v:vscale(Y,b),k:add(mul(a,norm(X)),mul(b,norm(Y)))}}
function gg(c){return{a:read(".205"),b:read(".485"),c:c?read(".125"):Z,u:origin,v:vscale(hc,read(".36")),k:mul(read(".36"),norm(hc))}}
function swap(a){return{a:a.b,b:a.a,c:a.c,u:a.v,v:a.u,k:a.k}}
function marginal(p,m,beta,Q,wantR=false){let z=add(p,beta),mp=vscale(m,div(p,z)),t=mul(z,dist(mp,Q)),fac=expneg(mul(div(mul(p,beta),z),norm(m))),pref=div(sc(mul(mul(p,root(p)),fac),2),mul(sqrtpi,z)),[f0,f1]=boys(t);return wantR?mul(div(pref,z),add(f0,mul(t,sub(f0,f1)))):mul(pref,f0)}
function local(p,m){let beta=C,z=add(p,beta),gauss=mul(mul(div(p,z),root(div(p,z))),expneg(mul(div(mul(p,beta),z),norm(m))));return sum([neg(marginal(p,m,Z,hc)),neg(marginal(p,m,Z,origin)),marginal(p,m,A,origin),mul(A,marginal(p,m,B,origin,true)),mul(D,gauss)])}
function projector(a,b,ell,term){
let [ex,coef]=channels[ell][term],q=add(a.b,b.b),h=vadd(a.v,b.v),K=sub(add(a.k,b.k),div(norm(h),q)),z=sub(sum([a.a,b.a,ex]),div(add(sq(a.c),sq(b.c)),q)),kap=div(sc(mul(a.c,b.c),2),q),U=vadd(a.u,vscale(h,div(a.c,q))),V=vadd(b.u,vscale(h,div(b.c,q))),fac=mul(coef,inv32(q));if(sub(z,kap)[0]<=0n)throw Error("elliptic");
if(!a.c[1]||!b.c[1]){counts.projectorCross++;counts[ell?"pCross":"sCross"]++;if(ell)return angularP(z,K,U,V,fac);
let u=sc(root(norm(U)),2),v=sc(root(norm(V)),2),ep=expneg(sub(K,div(sq(add(u,v)),sc(z,4))));if(iszero(U)||iszero(V))return mul(fac,mul(ep,inv32(z)));let em=expneg(sub(K,div(sq(sub(u,v)),sc(z,4))));return mul(fac,div(sub(ep,em),mul(mul(u,v),root(z))))}
counts.projectorCorrelated++;counts[ell?"pCorr":"sCorr"]++;if([U[0],U[1],V[0],V[1]].some(x=>x[0]||x[1]))throw Error("not collinear");
let uv=sc(mul(U[2],V[2]),2),w0=add(sq(U[2]),sq(V[2])),J=Z,negPart=Z,posPart=Z;
for(let i=0;i<4096;i++){let t=[rat(i-2048,2048)[0],rat(i-2047,2048)[1]],den=sub(z,mul(kap,t)),W=add(w0,mul(uv,t));if(den[0]<=0n||W[1]<0n)throw Error("panel");if(W[0]<0n)W=[0n,W[1]];let e=sub(K,div(W,den)),f=mul(expneg(e),inv32(den));if(ell)f=sc(mul(f,t),3);J=add(J,f);if(i<2048)negPart=add(negPart,f);else posPart=add(posPart,f);counts.quadPanels++}
let v=mul(fac,sc(J,1,4096));panelReceipts.push({ell,term,interval:v,negativeHalf:mul(fac,sc(negPart,1,4096)),positiveHalf:mul(fac,sc(posPart,1,4096))});return v}
function prim(a,b){counts.primitive++;let aa=add(a.a,b.a),bb=add(a.b,b.b),cc=add(a.c,b.c),u=vadd(a.u,b.u),v=vadd(a.v,b.v),k=add(a.k,b.k),det=sub(mul(aa,bb),sq(cc));if(det[0]<=0n)throw Error("SPD");let Jx=div(bb,det),Jy=div(aa,det),Jxy=div(cc,det),mx=vadd(vscale(u,Jx),vscale(v,Jxy)),my=vadd(vscale(u,Jxy),vscale(v,Jy)),O2=mul(inv32(det),expneg(sub(k,add(dot(u,mx),dot(v,my)))));
// alternate kinetic via ket Laplacian -1/2 sum Δ; expectation of quadratic gradients with covariance J/2.
let e1=vsub(vsub(vscale(mx,b.a),vscale(my,b.c)),b.u),e2=vsub(vsub(vscale(my,b.b),vscale(mx,b.c)),b.v);
let tr=sub(add(mul(add(sq(b.a),sq(b.c)),Jx),mul(add(sq(b.b),sq(b.c)),Jy)),sc(mul(mul(b.c,add(b.a,b.b)),Jxy),2));
let tk=mul(O2,sub(sub(sc(add(b.a,b.b),3),sc(add(norm(e1),norm(e2)),2)),sc(tr,3)));
let px=div(O,Jx),py=div(O,Jy),p12=div(O,sub(add(Jx,Jy),sc(Jxy,2))),loc=sum([local(px,mx),local(py,my),marginal(p12,vsub(mx,my),Z,origin),div(O,r)]),proj=sum(channels.flatMap((terms,ell)=>terms.flatMap((_,term)=>[projector(a,b,ell,term),projector(swap(a),swap(b),ell,term)])));
return{g:O2,h:sum([tk,mul(O2,loc),proj])}}
function sym(a,b){let G=Z,H=Z;for(let x of[a,swap(a)])for(let y of[b,swap(b)]){let v=prim(x,y);G=add(G,v.g);H=add(H,v.h)}return{g:G,h:H}}
function oldPair(i,j,k,l){let p=pair[pairIndex[i][k]],q=pair[pairIndex[j][l]],x=pair[pairIndex[i][l]],y=pair[pairIndex[j][k]],Gg=sc(add(mul(p.S,q.S),mul(x.S,y.S)),2),Hh=add(sc(sum([mul(p.h,q.S),mul(p.S,q.h),mul(x.h,y.S),mul(x.S,y.h),eris[pairIndex[i][k]][pairIndex[j][l]],eris[pairIndex[i][l]][pairIndex[j][k]]]),2),div(Gg,r));return{g:Gg,h:Hh}}
let validation=[];for(let[i,j,k,l]of [[0,0,10,10],[3,8,17,20],[22,23,1,10],[18,18,7,15]]){let v=sym(orig(i,j),orig(k,l)),p=oldPair(i,j,k,l);for(let label of["g","h"])if(v[label][0]>p[label][1]||p[label][0]>v[label][1])throw Error("uncorr validation");validation.push({i,j,k,l,match:true})}
const tick=10n**48n,scale45=10n**15n;function nested(x,y){return x[0]>=BigInt(y[0])*scale45&&x[1]<=BigInt(y[1])*scale45}
function energy(N,H,ar){if(N[0]<=0n)throw Error("norm");let E=div(H,N),ticks=[fl(E[0],tick),ce(E[1],tick)];if(ticks.map(String).join()!==ar.ticks.join())throw Error("ticks "+ticks);for(let[k,x]of [["norm",N],["num",H],["E",E]])if(!nested(x,ar[k]))throw Error("nested "+k);return {N,H,E,ticks}}
let donor=energy(old[0].N,old[0].H,base.donor),prior=energy(old[1].N,old[1].H,base.first.ci),continuation=energy(old[2].N,old[2].H,base.continuation.ci),out={};
for(let [idx,name]of [[3,"gem"],[4,"control"]]){let q=gg(name==="gem"),rows=pair.map(p=>sym(orig(p.i,p.j),q));rows.push(sym(q,q));let N=old[idx].N,H=old[idx].H,Q=qs[idx].map(BigInt);for(let [i,x]of rows.entries()){for(let k of["g","h"])if(!nested(x[k],author.results[name].ext[i][k]))throw Error("ext "+name+i+k);let w=Q[i]*Q[325]*(i===325?1n:2n);N=add(N,sc(x.g,w));H=add(H,sc(x.h,w))}out[name]={rows,...energy(N,H,author.results[name].r)}}
if(counts.primitive!==2624||counts.projectorCorrelated!==32||counts.quadPanels!==131072||counts.projectorCross!==20960||counts.sCross!==10480||counts.pCross!==10480||counts.sCorr!==16||counts.pCorr!==16)throw Error("counts");
let lo=prior.ticks[0]<continuation.ticks[0]?prior.ticks[0]:continuation.ticks[0],up=prior.ticks[1]<continuation.ticks[1]?prior.ticks[1]:continuation.ticks[1],gain=lo-out.gem.ticks[1],cgain=lo-out.control.ticks[1],adv=out.control.ticks[0]-out.gem.ticks[1],deficit=out.gem.ticks[1]+758550000000n,oldDef=up+758550000000n,target=ce(oldDef,4n);
if(gain<target||adv<1000000000n||deficit<=5000000000n)throw Error("gates");
let widths={};if(panelReceipts.length!==32)throw Error("receipts");for(let p of panelReceipts)if(p.ell&&p.negativeHalf[1]>0n)throw Error("signed negative");
for(let ell of [0,1])for(let term of [0,1]){let z=panelReceipts.filter(p=>p.ell===ell&&p.term===term),tot=z.reduce((a,p)=>add(a,p.interval),Z),w=tot[1]-tot[0],q=BigInt(author.results.gem.q.at(-1)),tickWidth=ce(w*q*q*10n**12n,out.gem.N[0]);widths[ell+"_"+term]={sum:tot,width:w,ticks12:tickWidth}}
return JSON.parse(JSON.stringify({scale:F,oldCount,panelReceipts,widths,counts,validation,donor,prior,continuation,out,gain,cgain,adv,deficit,oldDef,target,closureFloorTicks:fl(gain*100n*10n**12n,oldDef),primary:true,matched:true,stretch:false},(_,x)=>typeof x==="bigint"?String(x):x))
}
if(typeof module!=='undefined'&&require.main===module){const fs=require('fs'),read=f=>JSON.parse(fs.readFileSync(f,'utf8'));console.log(JSON.stringify(verify(read('prior-BFD-rows.json'),read('author-rows.json'),read('baseline.json')),null,2));}