function mgPotential(step=1,t=4){
 const S=10n**30n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),I=(n,d=1n)=>[fl(BigInt(n)*S,BigInt(d)),ce(BigInt(n)*S,BigInt(d))],plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>plus(a,neg(b)),mul=(a,b)=>{let p=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((a,b)=>a<b?-1:a>b?1:0);return[fl(p[0],S),ce(p[3],S)]},div=(a,b)=>{if(b[0]<=0n)throw Error("den");return mul(a,[fl(S*S,b[1]),ce(S*S,b[0])])},sc=(a,n,d=1n)=>mul(a,I(n,d)),pow=(a,k)=>{let z=I(1);for(let j=0;j<k;j++)z=mul(z,a);return z},one=I(1),zero=I(0);
 function expNeg(x){if(x[0]<0n)throw Error("exp sign");if(x[0]>=120n*S)return[0n,1n];let y=x.slice(),h=0;while(y[1]>S/4n){y=[fl(y[0],2n),ce(y[1],2n)];h++}let t=one,z=one;for(let k=1;k<=24;k++){t=sc(mul(t,y),1,k);z=plus(z,t)}let next=sc(mul(t,y),1,25),tail=div(next,sub(one,sc(y,1,26)));let l=fl(S*S,z[1]+tail[1]),u=ce(S*S,z[0]);for(let k=0;k<h;k++){l=fl(l*l,S);u=ce(u*u,S)}return[l,u]}
 // Named Mg scalar STU: local ul zero, s,p,d Gaussian corrections.
 const channels=[[I(2653,1000),I(13325,1000)],[I(3120,1000),I(-1574,1000)],[I(1),I(0)]];
 let nodes=[0];while(nodes.at(-1)<160000){let x=nodes.at(-1),h=step*(x<16000?5:x<32000?10:x<64000?40:160);nodes.push(Math.min(160000,x+h))}
 if(t!==0&&(!Number.isSafeInteger(t)||t<=0||!nodes.includes(8000*t)))throw Error("kink");
 function node(i){let r=I(i,4000),r2=pow(r,2),ex=channels.map(([a,c])=>expNeg(mul(a,r2))),reserve=t===0?zero:i>=8000*t?I(-1,t):sub(I(1,t),sc(r,1,t*t)),vals=channels.map(([a,c],j)=>plus(mul(c,ex[j]),reserve));return {r,ex,vals};}
 let prev=node(0),cells=[];for(let j=1;j<nodes.length;j++){let next=node(nodes[j]),x=prev.r,y=next.r,h=I(nodes[j]-nodes[j-1],4000),mid=sc(plus(x,y),1,2);
  const err=channels.map(([a,c],i)=>{let ab=c[0]<0n?neg(c):c,curv=mul(ab,mul(plus(sc(mul(pow(a,2),pow(y,2)),4),sc(a,2)),prev.ex[i]));return sc(mul(curv,pow(h,2)),1,8)[1]});
  // -2/r concave: endpoint chord is a lower bound; midpoint tangent is upper.
  let clo=[0n,0n],chi=[0n,0n];if(nodes[j-1]>0){clo=[neg(div(I(2),x))[0],neg(div(I(2),y))[0]];let tang=r=>sub(div(sc(r,2),pow(mid,2)),div(I(4),mid));chi=[tang(x)[1],tang(y)[1]];}
  let lo=err.map((e,l)=>[prev.vals[l][0]-e+clo[0],next.vals[l][0]-e+clo[1]]),hi=err.map((e,l)=>[prev.vals[l][1]+e+chi[0],next.vals[l][1]+e+chi[1]]);
  cells.push({i0:nodes[j-1],i1:nodes[j],lo:lo[0],hi:hi[0],pLo:lo[1],pHi:hi[1],localLo:lo[2],err:err.map(String)});prev=next;
 }return{S:String(S),nodes,cells};
}
function barePotential(step=1){return mgPotential(step,0)}
function bInertia(z,E,l=0,affine=false){
 let S=BigInt(z.S),U=4000n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),abs=x=>x>=0n?x:-x,lambda=BigInt(E),n=z.cells.length,diag=Array(n).fill(0n),diagHi=Array(n).fill(0n),offlo=[],offhi=[],minK=null;
 for(let [i,c]of z.cells.entries()){let h=BigInt(c.i1-c.i0),base=(l===0?c.lo:l===1?c.pLo:c.localLo).map(BigInt);if(l){let ang=fl(BigInt(l*(l+1))*U*U*S,2n*BigInt(c.i1)**2n);let x=BigInt(c.i0),y=BigInt(c.i1);base=base.map((v,j)=>v+(j===0&&affine?fl(BigInt(l*(l+1))*U*U*S*(3n*y-2n*x),2n*y**3n):ang))}let p=base[0]-lambda,q=base[1]-base[0],min=p<(p+q)?p:p+q,Knum=9n*S*U*(i===0?U-4n*h:U)+2n*h*h*min,Kden=2n*h*h*S;if(Knum<=0n)throw Error("Schur");if(minK===null)minK=[Knum,Kden];else if(Knum*minK[1]<minK[0]*Kden)minK=[Knum,Kden];
 let A=p*S*Knum-p*p*Kden,B=q*S*Knum-2n*p*q*Kden,C=-q*q*Kden,den=60n*U*S*S*Knum,combine=(a,b,c)=>h*(a*A+b*B+c*C),stiffDen=2n*h,stiffNum=i===0?U-4n*h:U;
 function el(a,b,c,sign){let mass=combine(a,b,c),nn=BigInt(sign)*stiffNum*den+mass*stiffDen,dd=stiffDen*den;return[fl(nn*S,dd),ce(nn*S,dd)]}
 let LL=el(20n,5n,2n,1),LR=el(10n,5n,3n,-1),RR=el(20n,15n,12n,1);if(i){diag[i-1]+=LL[0];diagHi[i-1]+=LL[1];offlo.push(LR[0]);offhi.push(LR[1])}diag[i]+=RR[0];diagHi[i]+=RR[1]}
 let p=[diag[0],diagHi[0]],minAbs=null,negative=0,checks=0,firstFail=-1;
 for(let i=0;i<n;i++){if(p[0]<=0n&&p[1]>=0n){firstFail=i;break}if(p[1]<0n)negative++;let a=p[0]>0n?p[0]:-p[1];if(minAbs===null||a<minAbs)minAbs=a;checks++;if(i+1===n)break;let u=offlo[i],v=offhi[i],sqlo=u<=0n&&v>=0n?0n:(u*u<v*v?u*u:v*v),sqhi=u*u>v*v?u*u:v*v;let X=[];for(let num of [sqlo,sqhi])for(let den of p)X.push(den>0n?[fl(num,den),ce(num,den)]:[fl(-num,-den),ce(-num,-den)]);let qlo=X.reduce((a,b)=>a<b[0]?a:b[0],X[0][0]),qhi=X.reduce((a,b)=>a>b[1]?a:b[1],X[0][1]);p=[diag[i+1]-qhi,diagHi[i+1]-qlo]}
 return{E:String(lambda),l,n,checks,minAbs:String(minAbs),firstFail,negative,pass:firstFail<0,minK:minK.map(String)}
}

function physical(z,s0,p0){
const S=10n**30n,U=4000n,Q=10n**12n,T=10n**12n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),I=(a,b=1n)=>[fl(BigInt(a)*S,BigInt(b)),ce(BigInt(a)*S,BigInt(b))],ad=(a,b)=>[a[0]+b[0],a[1]+b[1]],ng=a=>[-a[1],-a[0]],sub=(a,b)=>ad(a,ng(b)),mn=a=>a.reduce((x,y)=>x<y?x:y),mx=a=>a.reduce((x,y)=>x>y?x:y),mu=(a,b)=>{let v=a.flatMap(x=>b.map(y=>x*y));return[fl(mn(v),S),ce(mx(v),S)]},sc=(a,n,d=1n)=>mu(a,I(n,d)),div=(a,b)=>{if(b[0]<=0n)throw Error("nonpositive div");let z=a.flatMap(x=>b.map(y=>[fl(x*S,y),ce(x*S,y)]));return[mn(z.map(x=>x[0])),mx(z.map(x=>x[1]))]},zero=I(0),one=I(1),check=(x,m)=>{if(!x)throw Error(m)};
const n=z.nodes.length,nodes=z.nodes.map(BigInt);check(n===6201,"nodes");
const s=s0.map(BigInt),p=p0.map(BigInt);for(let v of [s,p])check(v.length===n&&v[0]===0n&&v.at(-1)===0n&&v.every(x=>x>=0n),"positive hats");
let P={s,p};function conv(a,b){let q=Array.from({length:a.length+b.length-1},()=>zero);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)q[i+j]=ad(q[i+j],mu(a[i],b[j]));return q}function integ(a){return a.reduce((q,v,j)=>ad(q,sc(v,1,BigInt(j+1))),zero)}function pol(v,i){return[I(v[i],Q),I(v[i+1]-v[i],Q)]}function dens(a,b,i){return conv(pol(P[a],i),pol(P[b],i))}
function reciprocal(x,y,k){let a=I(U**BigInt(k),x**BigInt(k)),b=I(U**BigInt(k),y**BigInt(k)),v=I((2n*U)**BigInt(k),(x+y)**BigInt(k)),d=sc(v,-2n*BigInt(k)*(y-x),x+y);return {lo:[sub(v,sc(d,1,2)),d],hi:[a,sub(b,a)]}}
function boundedIntegral(poly,lo,hi,len){let a=mu(integ(conv(poly,lo)),len),b=mu(integ(conv(poly,hi)),len);return [a[0],b[1]]}
function oneBody(a,b,l){let n0=zero,k0=zero,v0=zero,c0=zero,exactMass=0n;for(let i=0;i<n-1;i++){let x=nodes[i],y=nodes[i+1],h=y-x,len=I(h,U),f=P[a],g=P[b],d=dens(a,b,i),c=z.cells[i],left=f[i],right=f[i+1],m0=g[i],m1=g[i+1];
exactMass+=h*(2n*left*m0+left*m1+right*m0+2n*right*m1);
n0=ad(n0,mu(integ(d),len));k0=ad(k0,I((right-left)*(m1-m0)*U,2n*h*Q*Q));let V=L=>L.map(BigInt),lo=V(l===0?c.lo:c.pLo),hi=V(l===0?c.hi:c.pHi),[L,R]=lo,[Lh,Rh]=hi;v0=ad(v0,boundedIntegral(d,[[L,L],[R-L,R-L]],[[Lh,Lh],[Rh-Lh,Rh-Lh]],len));if(!x){v0=ad(v0,I(-right*m1,Q*Q));if(l)c0=ad(c0,I(BigInt(l*(l+1))*right*m1*U,2n*h*Q*Q))}else if(l){let r=reciprocal(x,y,2);c0=ad(c0,sc(boundedIntegral(d,r.lo,r.hi,len),l*(l+1),2))}}
let exactNorm=I(exactMass,6n*U*Q*Q);check(exactNorm[0]>=n0[0]&&exactNorm[1]<=n0[1],"norm integral");return {N:exactNorm,numerator:exactMass,H:ad(ad(k0,v0),c0),kin:k0,pot:v0,cent:c0}}
function kernel(a,b,c,d,l){let cumF=zero,cumG=zero,res=zero;for(let i=0;i<n-1;i++){let x=nodes[i],y=nodes[i+1],h=y-x,len=I(h,U),F=dens(a,b,i),G=dens(c,d,i),rad=[one];for(let k=0;k<l;k++)rad=conv(rad,[I(x,U),len]);let Fr=conv(F,rad),Gr=conv(G,rad),preF=[cumF,...Fr.map((q,j)=>sc(mu(q,len),1,j+1))],preG=[cumG,...Gr.map((q,j)=>sc(mu(q,len),1,j+1))];if(!x){let first=I(2n*h*P[a][1]*P[b][1]*P[c][1]*P[d][1],U*Q**4n*5n*BigInt(l+3));res=ad(res,first)}else{let rec=reciprocal(x,y,l+1),p1=conv(F,preG),p2=conv(G,preF);res=ad(res,ad(boundedIntegral(p1,rec.lo,rec.hi,len),boundedIntegral(p2,rec.lo,rec.hi,len)))}cumF=ad(cumF,mu(integ(Fr),len));cumG=ad(cumG,mu(integ(Gr),len))}check(res[0]<=res[1],"kernel");return {value:res,cumF,cumG}}

let hs=oneBody("s","s",0),hp=oneBody("p","p",1),J=kernel("s","s","p","p",0),K=kernel("s","p","s","p",1),den=mu(hs.N,hp.N),direct=div(J.value,den),exchange=sc(div(K.value,den),1,3),oneS=div(hs.H,hs.N),oneP=div(hp.H,hp.N),sum=ad(oneS,oneP),triplet=sub(ad(sum,direct),exchange),singlet=ad(ad(sum,direct),exchange),ticks=x=>[fl(x[0]*T,S),ce(x[1]*T,S)];
return JSON.parse(JSON.stringify({hs,hp,J,K,direct,exchange,oneS,oneP,triplet,singlet,ticks:{triplet:ticks(triplet),singlet:ticks(singlet),directOnly:ticks(ad(sum,direct)),exchange:ticks(exchange)}},(_,v)=>typeof v==="bigint"?String(v):v))}
function auxUpper(z,s0,p0){
const S=10n**30n,U=4000n,Q=10n**12n,T=10n**12n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),I=(a,b=1n)=>[fl(BigInt(a)*S,BigInt(b)),ce(BigInt(a)*S,BigInt(b))],ad=(a,b)=>[a[0]+b[0],a[1]+b[1]],ng=a=>[-a[1],-a[0]],sub=(a,b)=>ad(a,ng(b)),mn=a=>a.reduce((x,y)=>x<y?x:y),mx=a=>a.reduce((x,y)=>x>y?x:y),mu=(a,b)=>{let v=a.flatMap(x=>b.map(y=>x*y));return[fl(mn(v),S),ce(mx(v),S)]},sc=(a,n,d=1n)=>mu(a,I(n,d)),div=(a,b)=>{if(b[0]<=0n)throw Error("nonpositive div");let z=a.flatMap(x=>b.map(y=>[fl(x*S,y),ce(x*S,y)]));return[mn(z.map(x=>x[0])),mx(z.map(x=>x[1]))]},zero=I(0),one=I(1),check=(x,m)=>{if(!x)throw Error(m)};
const n=z.nodes.length,nodes=z.nodes.map(BigInt);check(n===6201,"nodes");
const s=s0.map(BigInt),p=p0.map(BigInt);for(let v of [s,p])check(v.length===n&&v[0]===0n&&v.at(-1)===0n&&v.every(x=>x>=0n),"positive hats");
let P={s,p};function conv(a,b){let q=Array.from({length:a.length+b.length-1},()=>zero);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)q[i+j]=ad(q[i+j],mu(a[i],b[j]));return q}function integ(a){return a.reduce((q,v,j)=>ad(q,sc(v,1,BigInt(j+1))),zero)}function pol(v,i){return[I(v[i],Q),I(v[i+1]-v[i],Q)]}function dens(a,b,i){return conv(pol(P[a],i),pol(P[b],i))}
function reciprocal(x,y,k){let a=I(U**BigInt(k),x**BigInt(k)),b=I(U**BigInt(k),y**BigInt(k)),v=I((2n*U)**BigInt(k),(x+y)**BigInt(k)),d=sc(v,-2n*BigInt(k)*(y-x),x+y);return {lo:[sub(v,sc(d,1,2)),d],hi:[a,sub(b,a)]}}
function boundedIntegral(poly,lo,hi,len){let a=mu(integ(conv(poly,lo)),len),b=mu(integ(conv(poly,hi)),len);return [a[0],b[1]]}
function oneBody(a,b,l){let n0=zero,k0=zero,v0=zero,c0=zero,exactMass=0n;for(let i=0;i<n-1;i++){let x=nodes[i],y=nodes[i+1],h=y-x,len=I(h,U),f=P[a],g=P[b],d=dens(a,b,i),c=z.cells[i],left=f[i],right=f[i+1],m0=g[i],m1=g[i+1];
exactMass+=h*(2n*left*m0+left*m1+right*m0+2n*right*m1);
n0=ad(n0,mu(integ(d),len));k0=ad(k0,I((right-left)*(m1-m0)*U,2n*h*Q*Q));let V=L=>L.map(BigInt),lo=V(l===0?c.lo:c.pLo),hi=V(l===0?c.hi:c.pHi),[L,R]=lo,[Lh,Rh]=hi;v0=ad(v0,boundedIntegral(d,[[L,L],[R-L,R-L]],[[Lh,Lh],[Rh-Lh,Rh-Lh]],len));if(!x){v0=ad(v0,I(-right*m1,Q*Q));if(l)c0=ad(c0,I(BigInt(l*(l+1))*right*m1*U,2n*h*Q*Q))}else if(l){let r=reciprocal(x,y,2);c0=ad(c0,sc(boundedIntegral(d,r.lo,r.hi,len),l*(l+1),2))}}
let exactNorm=I(exactMass,6n*U*Q*Q);check(exactNorm[0]>=n0[0]&&exactNorm[1]<=n0[1],"norm integral");return {N:exactNorm,numerator:exactMass,H:ad(ad(k0,v0),c0),kin:k0,pot:v0,cent:c0}}
function kernel(a,b,c,d,l){let cumF=zero,cumG=zero,res=zero;for(let i=0;i<n-1;i++){let x=nodes[i],y=nodes[i+1],h=y-x,len=I(h,U),F=dens(a,b,i),G=dens(c,d,i),rad=[one];for(let k=0;k<l;k++)rad=conv(rad,[I(x,U),len]);let Fr=conv(F,rad),Gr=conv(G,rad),preF=[cumF,...Fr.map((q,j)=>sc(mu(q,len),1,j+1))],preG=[cumG,...Gr.map((q,j)=>sc(mu(q,len),1,j+1))];if(!x){let first=I(2n*h*P[a][1]*P[b][1]*P[c][1]*P[d][1],U*Q**4n*5n*BigInt(l+3));res=ad(res,first)}else{let rec=reciprocal(x,y,l+1),p1=conv(F,preG),p2=conv(G,preF);res=ad(res,ad(boundedIntegral(p1,rec.lo,rec.hi,len),boundedIntegral(p2,rec.lo,rec.hi,len)))}cumF=ad(cumF,mu(integ(Fr),len));cumG=ad(cumG,mu(integ(Gr),len))}check(res[0]<=res[1],"kernel");return {value:res,cumF,cumG}}


function fMoment(a){let v=zero;for(let i=0;i<n-1;i++){let h=I(nodes[i+1]-nodes[i],U),f=x=>I(mx([-24000n,24000n-x]),144000n),l=f(nodes[i]),r=f(nodes[i+1]);v=ad(v,mu(integ(conv(dens(a,a,i),[l,sub(r,l)])),h))}return v}
let out={};for(let [a,l]of [["s",0],["p",1]]){let b=oneBody(a,a,l),f=fMoment(a),k=ad(b.H,f),u=div(k,b.N);out[a]={...b,f,k,aux:u,up:ce(u[1]*T,S)}}
return JSON.parse(JSON.stringify(out,(_,v)=>typeof v==="bigint"?String(v):v))}
function propose(z,q,l,shift){let n=z.nodes.length-2,diag=new Float64Array(n),off=new Float64Array(n-1),md=new Float64Array(n),mo=new Float64Array(n-1),S=Number(z.S),f=x=>Math.max(-1/6,1/6-x/4000/36);
for(let i=0;i<z.cells.length;i++){let c=z.cells[i],x=c.i0/4000,y=c.i1/4000,h=y-x,lo=l===0?c.lo:c.pLo,hi=l===0?c.hi:c.pHi,p=(Number(lo[0])+Number(hi[0]))/(2*S)+f(c.i0),r=(Number(lo[1])+Number(hi[1]))/(2*S)+f(c.i1);if(l&&x){p+=(1/(x*x)+1/(y*y)-2*(x-y)/(y*y*y))/2;r+=1/(y*y)}
let d0=1/(2*h)+h*(3*p+r)/12,d1=1/(2*h)+h*(p+3*r)/12,o=-1/(2*h)+h*(p+r)/12;if(!x){d1-=1;if(l)d1+=1/h;}let L=i-1,R=i;if(L>=0){diag[L]+=d0;md[L]+=h/3}if(R<n){diag[R]+=d1;md[R]+=h/3}if(L>=0&&R<n){off[L]+=o;mo[L]+=h/6}}
for(let i=0;i<n;i++)diag[i]-=shift*md[i];for(let i=0;i<n-1;i++)off[i]-=shift*mo[i];let piv=diag.slice(),lows=new Float64Array(n-1);for(let i=0;i<n;i++){if(i){lows[i-1]=off[i-1]/piv[i-1];piv[i]-=lows[i-1]*off[i-1]}if(!(piv[i]>0)||!Number.isFinite(piv[i]))throw Error('proposal pivot')}
let v=Float64Array.from(q.slice(1,-1),Number),maxEver=0;for(let k=0;k<8;k++){let b=v.map((x,i)=>md[i]*x+(i?mo[i-1]*v[i-1]:0)+(i+1<n?mo[i]*v[i+1]:0));for(let i=1;i<n;i++)b[i]-=lows[i-1]*b[i-1];for(let i=0;i<n;i++)b[i]/=piv[i];for(let i=n-2;i>=0;i--)b[i]-=lows[i]*b[i+1];let m=Math.max(...b.map(Math.abs));if(!(m>0)||b.some(x=>x<0))throw Error('proposal positivity');maxEver=Math.max(maxEver,m);v=b.map(x=>x/m)}
let qq=[0,...Array.from(v,x=>Math.round(x*1e12)),0];if(qq.some(x=>!Number.isSafeInteger(x)||x<0))throw Error('proposal rounding');return {q:qq,shift,iterations:8,minPivot:Math.min(...piv),maxEver}}

function prepare(s,p,old){
const k=mgPotential(1,6),z=barePotential(1),test=e=>bInertia(k,BigInt(e)*10n**24n,1,true);
if(k.cells.length!==6200||z.cells.length!==6200)throw Error('cap');
let p0=[-422940,-422700,-422500].map(x=>({x,...test(x)})),p2=[-320000,-310000,-300000,-299501].map(x=>({x,...test(x)})),good0=p0.filter(x=>x.pass&&x.negative===0),good=p2.filter(x=>x.pass&&x.negative<=1);
let c=Math.max(-422940,...good0.map(x=>x.x)),a=-564798,oldP=old.map((v,i)=>String(BigInt(v)*BigInt(z.nodes[i])/4000n)),prior=physical(z,old,oldP),donor=physical(z,s,p),U=BigInt(donor.ticks.triplet[1]),Sg=BigInt(donor.ticks.singlet[1]),ion=-666270000000n,low=2n*BigInt(c)*1000000n,L2=BigInt(a-274605)*1000000n;if(low<L2)L2=low;
let prelim={p0,p2,a,c,prior,donor,sourceOnly:{L2:String(L2),L1even:String(low)},gates:{tripletGain:String(-838560925954n-U),oldSameTrialGain:String(BigInt(prior.ticks.triplet[0])-U),tripletIon:String(ion-U),singletIon:String(ion-Sg),L2Margin:String(L2-U),L1evenMargin:String(low-U)}};
if(!good.length)return {...prelim,blocked:"p2 count unavailable, no full odd singlet test"};
let d=Math.min(-299501,-274605,Math.max(...good.map(x=>x.x))),base=a+c,rem=Math.min(a+d,2*c),other=BigInt(rem)*1000000n;prelim.d=d;prelim.sourceOnly.other=String(other);prelim.gates.orbitalMargin=String(other-U);
let newS=propose(z,s,0,-.566),newP=propose(z,p,1,-.424),oldU=auxUpper(z,s,p),newU=auxUpper(z,newS.q,newP.q),P=10n**30n,ce=(x,y)=>(x+y-1n)/y;
function anchors(x){let es=BigInt(x.s.up)-BigInt(a)*1000000n,ep=BigInt(x.p.up)-BigInt(c)*1000000n;if(es<0n||ep<0n)throw Error('floor violation');let epss=ce(es*P,BigInt(c-a)*1000000n),epsp=ce(ep*P,BigInt(d-c)*1000000n);if(epss>=P||epsp>=P)throw Error('no pair fidelity');let ell=P-(P-epss)*(P-epsp)/P;return {a,c,d,base,rem,delta:rem-base,epss:String(epss),epsp:String(epsp),ell:String(ell)}}
return {...prelim,newS,newP,oldU,newU,oldAnch:anchors(oldU),newAnch:anchors(newU)}}
if(typeof module!=="undefined"&&require.main===module){let fs=require("fs"),r=process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,"utf8")));console.log(JSON.stringify(prepare(r[0],r[1].q,r[2].q),null,2))}
