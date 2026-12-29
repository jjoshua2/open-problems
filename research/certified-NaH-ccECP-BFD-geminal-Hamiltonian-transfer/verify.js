function molecular(){
const S=10n**45n,fl=(a,b)=>{if(b<0n){a=-a;b=-b}let q=a/b;return a<0n&&a%b!==0n?q-1n:q},ce=(a,b)=>-fl(-a,b),I=(a,b=1)=>[fl(BigInt(a)*S,BigInt(b)),ce(BigInt(a)*S,BigInt(b))],A=(a,b)=>[a[0]+b[0],a[1]+b[1]],N=a=>[-a[1],-a[0]],D=(a,b)=>A(a,N(b)),C=(a,n,d=1n)=>{n=BigInt(n);d=BigInt(d);return n>=0n?[fl(a[0]*n,d),ce(a[1]*n,d)]:[fl(a[1]*n,d),ce(a[0]*n,d)]},M=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return[fl(p.reduce((x,y)=>x<y?x:y),S),ce(p.reduce((x,y)=>x>y?x:y),S)]},Q=(a,b)=>{if(b[0]<=0n)throw Error("div");return M(a,[fl(S*S,b[1]),ce(S*S,b[0])])},sq=a=>{let u=a[0]**2n,v=a[1]**2n;return[fl(a[0]<=0n&&a[1]>=0n?0n:u<v?u:v,S),ce(u>v?u:v,S)]},sum=a=>a.reduce(A,I(0)),zero=I(0),one=I(1),P=(a,k)=>{let z=one;while(k--)z=M(z,a);return z};
const dec=s=>{let [a,b=""]=String(s).split("."),neg=a[0]==="-";if(neg)a=a.slice(1);return I(BigInt(a+b)*(neg?-1n:1n),10n**BigInt(b.length))};
function isqrt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
function root(a){if(a[0]<0n)throw Error("sqrt");let l=isqrt(a[0]*S),u=isqrt(a[1]*S);return[l,u*u===a[1]*S?u:u+1n]}
function atan(q){let l=0n,h=0n;for(let i=0;i<100;i++){let d=BigInt(2*i+1)*BigInt(q)**BigInt(2*i+1),a=I(1,d);if(i%2){l-=a[1];h-=a[0]}else{l+=a[0];h+=a[1]}}return[l,h+ce(S,201n*BigInt(q)**201n)]}
let pi=D(C(atan(5),16),C(atan(239),4)),sqrtpi=root(pi);
function expneg(x){if(x[0]<0n){if(x[1]<0n)throw Error("negative expected exp");x=[0n,x[1]]}if(x[0]>=180n*S)return[0n,1n];let h=0;while(x[1]>S/4n){x=[fl(x[0],2n),ce(x[1],2n)];h++}let t=one,v=one;for(let k=1;k<=40;k++){t=C(M(t,x),1,k);v=A(v,t)}let next=C(M(t,x),1,41);v=[v[0],v[1]+2n*next[1]];let z=Q(one,v);while(h--)z=M(z,z);return z}
let bc=new Map;
function boys(t){if(t[0]<0n)throw Error("Boys");if(t[1]===0n)return[one,I(1,3)];let key=t.join(",");if(bc.has(key))return bc.get(key);let z;if(t[0]>=30n*S){let x=Q(sqrtpi,C(root(t),2)),e=expneg(t),tail=Q(e,C(t,2)),f0=[x[0]-tail[1],x[1]],f1=Q(D(f0,e),C(t,2));z=[f0,f1]}else{let term=one,s0=one,s1=I(1,3);for(let k=1;k<=220;k++){term=C(M(term,t),1,k);let e0=C(term,1,2*k+1),e1=C(term,1,2*k+3);s0=k%2?D(s0,e0):A(s0,e0);s1=k%2?D(s1,e1):A(s1,e1);if(term[1]<=2n&&BigInt(k)*S>t[1]){let n=C(M(term,t),1,k+1),e0=C(n,1,2*k+3),e1=C(n,1,2*k+5);s0=k%2?[s0[0],s0[1]+e0[1]]:[s0[0]-e0[1],s0[1]];s1=k%2?[s1[0],s1[1]+e1[1]]:[s1[0]-e1[1],s1[1]];z=[s0,s1];break}if(k===220)throw Error("Boys tail")}}if(z[0][0]<0n||z[1][0]<0n)throw Error("Boys positivity");bc.set(key,z);return z}
const R=dec("3.566669087504098"),origin=[zero,zero,zero],Hc=[zero,zero,R],addv=(a,b)=>a.map((x,i)=>A(x,b[i])),subv=(a,b)=>a.map((x,i)=>D(x,b[i])),scalev=(a,b)=>a.map(x=>M(x,b)),norm=a=>sum(a.map(sq)),dist=(a,b)=>norm(subv(a,b)),iszero=a=>a.every(x=>x[0]===0n&&x[1]===0n);
let orb=[];for(let x of [".02",".04",".08",".16",".32",".64","1.28","2.56"])orb.push({a:dec(x),r:origin,tag:"Na"+x});for(let x of [".04",".12",".36","1.08","3.24","9.72","29.16"])orb.push({a:dec(x),r:Hc,tag:"H"+x});orb.push({a:dec(".16"),r:[zero,zero,dec(".6")],tag:"Na axial"},{a:dec(".6"),r:[zero,zero,D(R,dec(".5"))],tag:"H axial"});for(let [r,a,tag]of [[origin,dec(".32"),"Na"],[Hc,dec(".75"),"H"]])for(let [x,y]of [[".7","0"],["-.7","0"],["0",".7"],["0","-.7"]])orb.push({a,r:addv(r,[dec(x),dec(y),zero]),tag:tag+x+","+y});if(orb.length!==25)throw Error("basis");
const PA=dec("4.311678"),PB=dec("1.925689"),PC=dec("1.549498"),PD=dec("-2.083137"), channels=[[[dec("5.377666"),dec("6.234064")],[dec("1.408414"),dec("9.075931")]],[[dec("1.379949"),dec("3.232724")],[dec("0.862453"),dec("2.494079")]]];
let n=orb.length,pp=[],pm=Array.from({length:n},()=>Array(n).fill(-1));
function inv32(p){return Q(one,M(p,root(p)))}
function prim(i,j){let a=orb[i].a,b=orb[j].a,ar=orb[i].r,br=orb[j].r,p=A(a,b),ab=Q(M(a,b),p),r2=dist(ar,br),Pc=scalev(addv(scalev(ar,a),scalev(br,b)),Q(one,p)),K=expneg(M(ab,r2)),S0=M(K,inv32(p)),T=M(M(ab,D(I(3),C(M(ab,r2),2))),S0);
function attraction(beta,center,wantR){let z=A(p,beta),Pz=scalev(Pc,Q(p,z)),fac=M(K,expneg(M(Q(M(p,beta),z),norm(Pc)))),t=M(z,dist(Pz,center)),[f0,f1]=boys(t),pref=Q(C(fac,2),M(sqrtpi,z));return wantR?M(Q(pref,z),D(M(A(one,t),f0),M(t,f1))):M(pref,f0)}
let nuclearH=N(attraction(zero,Hc,false)),zC=A(p,PC),kC=expneg(M(Q(M(p,PC),zC),norm(Pc))),gC=M(PD,M(M(K,kC),inv32(zC))),liLocal=sum([N(attraction(zero,origin,false)),attraction(PA,origin,false),M(PA,attraction(PB,origin,true)),gC]);
let aa=norm(ar),bb=norm(br),u=C(M(a,root(aa)),2),v=C(M(b,root(bb)),2),x=A(M(a,aa),M(b,bb)),P0=zero,P1=zero;
for(let [PG,PGc] of channels[0]){let z=A(p,PG),val;if(iszero(ar)||iszero(br)){let e=expneg(D(x,Q(sq(A(u,v)),C(z,4))));val=M(PGc,M(e,inv32(z)))}else{let ep=expneg(D(x,Q(sq(A(u,v)),C(z,4)))),em=expneg(D(x,Q(sq(D(u,v)),C(z,4))));val=M(PGc,Q(D(ep,em),M(M(u,v),root(z))))}P0=A(P0,val)}
if(!iszero(ar)&&!iszero(br))for(let [PP,PPc] of channels[1]){let zp=A(p,PP),w=Q(M(u,v),C(zp,2)),ep=expneg(D(x,Q(sq(A(u,v)),C(zp,4)))),em=expneg(D(x,Q(sq(D(u,v)),C(zp,4)))),f=Q(A(M(D(w,one),ep),M(A(w,one),em)),C(sq(w),2)),ang=Q(sum(ar.map((x,k)=>M(x,br[k]))),M(root(aa),root(bb)));P1=A(P1,C(M(PPc,M(inv32(zp),M(ang,f))),3))}
let h=sum([T,nuclearH,liLocal,P0,P1]);return {i,j,p,Pc,K,S0,h,T,nuclearH,liLocal,P0,P1}}
for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let k=pp.length;pp.push(prim(i,j));pm[i][j]=pm[j][i]=k}
let m=pp.length,eri=Array.from({length:m},()=>Array(m));for(let i=0;i<m;i++)for(let j=0;j<=i;j++){let a=pp[i],b=pp[j],s=A(a.p,b.p),t=M(Q(M(a.p,b.p),s),dist(a.Pc,b.Pc)),f=boys(t)[0],v=Q(C(M(M(a.K,b.K),f),2),M(M(sqrtpi,M(a.p,b.p)),root(s)));eri[i][j]=eri[j][i]=v}
const o=(i,j)=>pp[pm[i][j]].S0,h=(i,j)=>pp[pm[i][j]].h,g=(i,j,k,l)=>eri[pm[i][j]][pm[k][l]],mid=a=>Number(a[0]+a[1])/2/Number(S);
const pairs=[];for(let i=0;i<n;i++)for(let j=0;j<=i;j++)pairs.push([i,j]);
const G=(i,j,k,l)=>C(A(M(o(i,k),o(j,l)),M(o(i,l),o(j,k))),2);
const Ham=(i,j,k,l)=>A(C(sum([M(h(i,k),o(j,l)),M(o(i,k),h(j,l)),M(h(i,l),o(j,k)),M(o(i,l),h(j,k)),g(i,k,j,l),g(i,l,j,k)]),2),Q(G(i,j,k,l),R));
let status={orb:n,pairs:m,boysCache:bc.size,ERI:m*(m+1)/2};return {S,orb,pp,pm,eri,pairs,G,Ham,o,h,g,mid,status,fl,ce,I,A,N,D,C,M,Q,sum,zero,R,sq,root,expneg,boys,sqrtpi,dec,one,pi,addv,subv,scalev,norm,dist,iszero,origin,Hc,PA,PB,PC,PD,channels}
}
function correlated(md){
const {S,fl,ce,I,A,N,D,C,M,Q,sum,zero,one,sq,root,expneg,boys,sqrtpi,dec,addv,subv,scalev,norm,dist,iszero,origin,Hc,PA,PB,PC,PD,channels,R}=md;
const dot=(a,b)=>sum(a.map((x,i)=>M(x,b[i]))),scale=(a,b)=>scalev(a,b),inv32=z=>Q(one,M(z,root(z))),mat=r=>[[r.a,N(r.c)],[N(r.c),r.b]];
let oldprim=(i,j)=>{let x=md.orb[i],y=md.orb[j];return {a:x.a,b:y.a,c:zero,u:scale(x.r,x.a),v:scale(y.r,y.a),k:A(M(x.a,norm(x.r)),M(y.a,norm(y.r)))}};
let gem=(corr)=>({a:dec(".205"),b:dec(".485"),c:corr?dec(".125"):zero,u:origin,v:scale(Hc,dec(".36")),k:M(dec(".36"),norm(Hc))}),swap=r=>({a:r.b,b:r.a,c:r.c,u:r.v,v:r.u,k:r.k});
let counts={primitive:0,projectorCross:0,projectorCorrelated:0,quadPanels:0,sCross:0,pCross:0,sCorr:0,pCorr:0};
function overlap(a,b){let aa=A(a.a,b.a),bb=A(a.b,b.b),cc=A(a.c,b.c),u=addv(a.u,b.u),v=addv(a.v,b.v),k=A(a.k,b.k),det=D(M(aa,bb),sq(cc));if(det[0]<=0n)throw Error("non-SPD product");let xx=Q(bb,det),yy=Q(aa,det),xy=Q(cc,det),mx=addv(scale(u,xx),scale(v,xy)),my=addv(scale(u,xy),scale(v,yy)),e=D(k,A(dot(u,mx),dot(v,my))),O=M(inv32(det),expneg(e));return{xx,yy,xy,mx,my,O,det}}
function kinetic(a,b,o){let al=mat(a),be=mat(b),iv=[[o.xx,o.xy],[o.xy,o.yy]],m=[o.mx,o.my],h1=[a.u,a.v],h2=[b.u,b.v],eta=(mat,h)=>mat.map((row,i)=>subv(addv(scale(m[0],row[0]),scale(m[1],row[1])),h[i])),x=eta(al,h1),y=eta(be,h2),v=A(dot(x[0],y[0]),dot(x[1],y[1])),tr=zero;for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let k=0;k<2;k++)tr=A(tr,M(M(al[i][j],iv[j][k]),be[k][i]));return M(o.O,A(C(v,2),C(tr,3)))}
function coul(p,m,x,beta=zero,wantR=false){let z=A(p,beta),mp=scale(m,Q(p,z)),t=M(z,dist(mp,x)),e=expneg(M(Q(M(p,beta),z),norm(m))),pref=Q(C(M(M(p,root(p)),e),2),M(sqrtpi,z)),[f0,f1]=boys(t);return wantR?M(Q(pref,z),D(M(A(one,t),f0),M(t,f1))):M(pref,f0)}
function gauss(p,m,beta){let z=A(p,beta),p1=Q(p,z);return M(M(p1,root(p1)),expneg(M(Q(M(p,beta),z),norm(m))))}
function projector(a,b,ell,G,Gc){
let q=A(a.b,b.b),h=addv(a.v,b.v),K=D(A(a.k,b.k),Q(norm(h),q)),z=D(A(A(a.a,b.a),G),Q(A(sq(a.c),sq(b.c)),q)),kap=Q(C(M(a.c,b.c),2),q),U=addv(a.u,scale(h,Q(a.c,q))),V=addv(b.u,scale(h,Q(b.c,q))),fac=M(Gc,inv32(q)),res;
if(z[0]<=0n||D(z,kap)[0]<=0n)throw Error("projector radial coercivity");
if(a.c[1]===0n||b.c[1]===0n){counts.projectorCross++;counts[ell===0?"sCross":"pCross"]++;let u=C(root(norm(U)),2),v=C(root(norm(V)),2);if(ell===1&&(iszero(U)||iszero(V)))return zero;
let ep=expneg(D(K,Q(sq(A(u,v)),C(z,4))));
if(ell===0){if(iszero(U)||iszero(V))res=M(inv32(z),ep);else{let em=expneg(D(K,Q(sq(D(u,v)),C(z,4))));res=Q(D(ep,em),M(M(u,v),root(z)))}}
else{let w=Q(M(u,v),C(z,2)),em=expneg(D(K,Q(sq(D(u,v)),C(z,4)))),f=Q(A(M(D(w,one),ep),M(A(w,one),em)),C(sq(w),2)),ang=Q(dot(U,V),M(root(norm(U)),root(norm(V))));res=C(M(inv32(z),M(ang,f)),3)}}
else{counts.projectorCorrelated++;counts[ell===0?"sCorr":"pCorr"]++;if(![U[0],U[1],V[0],V[1]].every(x=>x[0]===0n&&x[1]===0n))throw Error("collinear required");let UV=C(M(U[2],V[2]),2),sumUV=A(sq(U[2]),sq(V[2])),J=zero;
for(let j=0;j<4096;j++){let t=[I(j-2048,2048)[0],I(j-2047,2048)[1]],den=D(z,M(kap,t));if(den[0]<=0n)throw Error("panel z");let w=A(sumUV,M(UV,t));if(w[1]<0n)throw Error("w");if(w[0]<0n)w=[0n,w[1]];let e=D(K,Q(w,den)),f=M(inv32(den),expneg(e));if(ell===1)f=C(M(f,t),3);J=A(J,f);counts.quadPanels++}res=C(J,1,4096)}
return M(fac,res)}
function primitive(a,b){counts.primitive++;let o=overlap(a,b),px=Q(one,o.xx),py=Q(one,o.yy),p12=Q(one,D(A(o.xx,o.yy),C(o.xy,2))),li=(p,m)=>sum([N(coul(p,m,origin)),coul(p,m,origin,PA),M(PA,coul(p,m,origin,PB,true)),M(PD,gauss(p,m,PC))]),loc=sum([N(coul(px,o.mx,Hc)),N(coul(py,o.my,Hc)),li(px,o.mx),li(py,o.my),coul(p12,subv(o.mx,o.my),origin),Q(one,R)]),h=A(A(kinetic(a,b,o),M(o.O,loc)),sum(channels.flatMap((terms,ell)=>terms.flatMap(([G,Gc])=>[projector(a,b,ell,G,Gc),projector(swap(a),swap(b),ell,G,Gc)]))));return {g:o.O,h}}
function sym(a,b){let gg=zero,hh=zero;for(let x of [a,swap(a)])for(let y of [b,swap(b)]){let r=primitive(x,y);gg=A(gg,r.g);hh=A(hh,r.h)}return {g:gg,h:hh}}
let validation=[];for(let [i,j,k,l] of [[0,0,10,10],[3,8,17,20],[22,23,1,10],[18,18,7,15]]){let a=sym(oldprim(i,j),oldprim(k,l)),g=md.G(i,j,k,l),h=md.Ham(i,j,k,l);if(a.g[0]>g[1]||g[0]>a.g[1]||a.h[0]>h[1]||h[0]>a.h[1])throw Error("uncorrelated reduction");validation.push([i,j,k,l])}
let extra={};for(let name of ["gem","control"]){let q=gem(name==="gem"),rows=md.pairs.map(([i,j])=>sym(oldprim(i,j),q));rows.push(sym(q,q));extra[name]=rows}
return {extra,counts,validation}
}
function solveGem(md,cross,prior,baselineOnly=false){
let {S,pairs,G,Ham,mid,fl,ce,A,C,zero}=md,old=pairs.length,m=old+1,oldq=prior.cq.map(BigInt);
if(old!==325||oldq.length!==old)throw Error("prior basis");
let gg=Array.from({length:old},()=>Array(old)),hh=Array.from({length:old},()=>Array(old));for(let i=0;i<old;i++)for(let j=0;j<=i;j++){let [a,b]=pairs[i],[c,d]=pairs[j];gg[i][j]=gg[j][i]=G(a,b,c,d);hh[i][j]=hh[j][i]=Ham(a,b,c,d)}
function exact(q,G,H){let norm=zero,num=zero;for(let a=0;a<q.length;a++)for(let b=0;b<=a;b++){let c=q[a]*q[b]*(a===b?1n:2n);if(c===0n)continue;norm=A(norm,C(G[a][b],c));num=A(num,C(H[a][b],c))}if(norm[0]<=0n)throw Error("norm");let v=num.flatMap(x=>norm.map(y=>[fl(x*S,y),ce(x*S,y)])),E=[v.map(x=>x[0]).reduce((a,b)=>a<b?a:b),v.map(x=>x[1]).reduce((a,b)=>a>b?a:b)],T=10n**12n;return {norm:norm.map(String),num:num.map(String),E:E.map(String),ticks:[fl(E[0]*T,S),ce(E[1]*T,S)].map(String)}}
let oldR=exact(oldq,gg,hh);if(!baselineOnly&&JSON.stringify(oldR)!==JSON.stringify(prior.ci))throw Error("same ccECP baseline exact witness not identical");
function matvec(a,x){return Float64Array.from(a,row=>{let v=0;for(let j=0;j<x.length;j++)v+=row[j]*x[j];return v})}
function dot(a,b){let s=0;for(let i=0;i<a.length;i++)s+=a[i]*b[i];return s}
function cholesky(a){let n=a.length,L=Array.from({length:n},()=>new Float64Array(n)),min=Infinity;for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let v=a[i][j];for(let k=0;k<j;k++)v-=L[i][k]*L[j][k];if(i===j){if(!(v>0&&Number.isFinite(v)))throw Error("factor "+i+" "+v);min=Math.min(min,v);L[i][i]=Math.sqrt(v)}else L[i][j]=v/L[j][j]}return {L,min}}
function solve(L,b){let n=b.length,x=b.slice();for(let i=0;i<n;i++){let s=x[i];for(let j=0;j<i;j++)s-=L[i][j]*x[j];x[i]=s/L[i][i]}for(let i=n-1;i>=0;i--){let s=x[i];for(let j=i+1;j<n;j++)s-=L[j][i]*x[j];x[i]=s/L[i][i]}return x}
function normalize(x,ov){let z=Math.sqrt(dot(x,matvec(ov,x)));if(!(z>0&&Number.isFinite(z)))throw Error("normalization");return x.map(v=>v/z)}
function round(x){let max=Math.max(...x.map(Math.abs));if(!(max>0))throw Error("round");return Array.from(x,z=>BigInt(Math.round(z/max*1e12)))}
if(baselineOnly){let diag=gg.map((r,i)=>Math.sqrt(mid(r[i]))),O=gg.map((r,i)=>Float64Array.from(r,(x,j)=>mid(x)/diag[i]/diag[j])),F=hh.map((r,i)=>Float64Array.from(r,(x,j)=>mid(x)/diag[i]/diag[j])),shift=F.map((r,i)=>Float64Array.from(r,(x,j)=>x+1.2*O[i][j])),{L,min}=cholesky(shift),x=normalize(Float64Array.from(oldq,(v,i)=>Number(v)*diag[i]),O),records=[];for(let stage=0;stage<2;stage++){for(let k=0;k<100;k++)x=normalize(solve(L,matvec(O,x)),O);let q=round(x.map((v,i)=>v/diag[i])),r=exact(q,gg,hh);records.push({cq:q.map(String),ci:r,min});x=normalize(Float64Array.from(q,(v,i)=>Number(v)*diag[i]),O)}return{status:md.status,donor:oldR,first:records[0],continuation:records[1]}}
let results={};for(let name of ["gem","control"]){let ext=cross.extra[name];if(ext.length!==m)throw Error("rows");let G=gg.map((r,i)=>r.concat([ext[i].g])).concat([ext.map(x=>x.g)]),H=hh.map((r,i)=>r.concat([ext[i].h])).concat([ext.map(x=>x.h)]),diag=G.map((r,i)=>Math.sqrt(mid(r[i]))),O=G.map((r,i)=>Float64Array.from(r,(x,j)=>mid(x)/diag[i]/diag[j])),F=H.map((r,i)=>Float64Array.from(r,(x,j)=>mid(x)/diag[i]/diag[j])),shift=F.map((r,i)=>Float64Array.from(r,(x,j)=>x+1.2*O[i][j])),{L,min}=cholesky(shift),x=normalize(Float64Array.from(oldq.concat([0n]),(x,i)=>Number(x)*diag[i]),O);
for(let k=0;k<100;k++)x=normalize(solve(L,matvec(O,x)),O);let q=round(x.map((x,i)=>x/diag[i])),r=exact(q,G,H);results[name]={q:q.map(String),r,min,ext:ext.map(x=>({g:x.g.map(String),h:x.h.map(String)}))}
}
let priorLower=BigInt(oldR.ticks[0]),gemU=BigInt(results.gem.r.ticks[1]),ctrlU=BigInt(results.control.r.ticks[1]),gain=priorLower-gemU,cgain=priorLower-ctrlU,madv=BigInt(results.control.r.ticks[0])-gemU;
return {status:md.status,counts:cross.counts,validation:cross.validation,prior:oldR,results,gain:gain.toString(),controlGain:cgain.toString(),matchedAdvantage:madv.toString(),primary:null,stretch:gemU<=-753550000000n,matched:madv>=1000000000n}
}

function scored(m,p){let z=solveGem(m,correlated(m),p.first),R=[p.first.ci,p.continuation.ci],lo=R.map(x=>BigInt(x.ticks[0])).reduce((a,b)=>a<b?a:b),up=R.map(x=>BigInt(x.ticks[1])).reduce((a,b)=>a<b?a:b),gu=BigInt(z.results.gem.r.ticks[1]),cu=BigInt(z.results.control.r.ticks[1]),target=(up+758550000000n+3n)/4n;return {...z,strongestBaseline:up.toString(),baselineLower:lo.toString(),gain:(lo-gu).toString(),controlGain:(lo-cu).toString(),target:target.toString(),primary:lo-gu>=target}}
if(typeof require==='function'&&require.main===module){let p=JSON.parse(require('fs').readFileSync(process.argv[2],'utf8')),m=molecular();console.log(JSON.stringify(process.argv[3]==='baseline'?solveGem(m,null,p,true):scored(m,p),null,2))}
