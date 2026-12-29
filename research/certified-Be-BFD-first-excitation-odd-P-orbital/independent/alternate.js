function audit(s0,p0,old,author){
const S=10n**50n,U=4000n,Q=10n**12n,T=10n**12n,F=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),C=(a,b)=>-F(-a,b),I=(a,b=1n)=>[F(BigInt(a)*S,BigInt(b)),C(BigInt(a)*S,BigInt(b))],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),mn=a=>a.reduce((x,y)=>x<y?x:y),mx=a=>a.reduce((x,y)=>x>y?x:y),mul=(a,b)=>{let t=a.flatMap(x=>b.map(y=>x*y));return[F(mn(t),S),C(mx(t),S)]},div=(a,b)=>{if(b[0]<=0n)throw Error('den');let t=a.flatMap(x=>b.map(y=>[F(x*S,y),C(x*S,y)]));return[mn(t.map(x=>x[0])),mx(t.map(x=>x[1]))]},sc=(a,n,d=1n)=>mul(a,I(n,d)),zero=I(0),one=I(1),ck=(x,m)=>{if(!x)throw Error(m)},sum=a=>a.reduce(add,zero),sq=a=>mul(a,a),cube=a=>mul(a,sq(a));
function exp(x){if(x[0]>=130n*S){ck(5n**130n>2n**130n*S,'tail');return [0n,1n]}let k=0;while(x[1]>S/8n){x=sc(x,1,2);k++}let t=one,s=one;for(let j=1;j<=48;j++){t=sc(mul(t,x),1,j);s=add(s,t)}let tail=div(sc(mul(t,x),1,49),sub(one,sc(x,1,50))),v=div(one,[s[0],s[1]+tail[1]]);while(k--)v=mul(v,v);return v}
let nodes=[0n];while(nodes.at(-1)<160000n){let x=nodes.at(-1);nodes.push(x+(x<16000n?5n:x<32000n?10n:x<64000n?40n:160n))}ck(nodes.length===6201&&nodes.at(-1)===160000n&&nodes.includes(48000n),'grid');
const A=I(4586860010n,1000000000n),B=I(2293717780n,1000000000n),D=I(2104019640n,1000000000n),L=I(2717239880n,1000000000n),b=I(9173720030n,1000000000n),d=I(-8125991460n,1000000000n),l=I(14904998100n,1000000000n);
let values=nodes.map(i=>{let r=I(i,U),r2=sq(r),ea=exp(mul(A,r2)),eb=exp(mul(B,r2)),ec=exp(mul(D,r2)),el=exp(mul(L,r2)),v=sum([i?sc(div(sub(ea,one),r),2):zero,mul(b,mul(r,eb)),mul(d,ec)]);return {r,ea,eb,ec,el,v,vs:add(v,mul(l,el))}});
let pot=nodes.slice(0,-1).map((x,i)=>{let y=nodes[i+1],dx=I(y-x,U),u=values[i],v=values[i+1],r=v.r,r2=sq(r);
let f1=add(sc(mul(sq(A),r),3),sc(mul(cube(A),cube(r)),4,3)),f=f1;
if(x){let f2=add(mul(add(sc(mul(sq(A),r),4),div(sc(A,2),u.r)),u.ea),div(sc(sub(one,v.ea),2),cube(u.r)));if(f2[1]<f1[1])f=f2}
let local=sum([sc(f,2),mul(b,mul(add(sc(mul(sq(B),cube(r)),4),sc(mul(B,r),6)),u.eb)),mul(neg(d),mul(add(sc(mul(sq(D),r2),4),sc(D,2)),u.ec))]),ss=add(local,mul(l,mul(add(sc(mul(sq(L),r2),4),sc(L,2)),u.el)));
return [ss,local].map((curv,j)=>{let err=sc(mul(curv,sq(dx)),1,8)[1],a=j?u.v:u.vs,b=j?v.v:v.vs;return {lo:[[a[0]-err,a[0]-err],[b[0]-err,b[0]-err]],hi:[[a[1]+err,a[1]+err],[b[1]+err,b[1]+err]]}})
});
const choose=(n,k)=>{let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a},prod=(a,b)=>{let m=a.length-1,n=b.length-1,r=Array.from({length:m+n+1},()=>zero);for(let i=0;i<=m;i++)for(let j=0;j<=n;j++)r[i+j]=add(r[i+j],sc(mul(a[i],b[j]),choose(m,i)*choose(n,j),choose(m+n,i+j)));return r},integ=a=>sc(sum(a),1,a.length),bint=(a,h)=>mul(integ(a),h),primitive=(a,h,c)=>{let r=[c];for(let i=0;i<a.length;i++)r.push(add(r[i],sc(mul(a[i],h),1,a.length)));return r};
function rec(x,y,k){let L=I(U**BigInt(k),x**BigInt(k)),R=I(U**BigInt(k),y**BigInt(k)),m=I((2n*U)**BigInt(k),(x+y)**BigInt(k)),d=sc(m,BigInt(k)*(y-x),x+y);return {lo:[add(m,d),sub(m,d)],hi:[L,R]}}
function covered(d,r,h){return [bint(prod(d,r.lo),h)[0],bint(prod(d,r.hi),h)[1]]}
let reserve=i=>i>=48000n?I(-1,6):sub(I(1,6),I(i,36n*U));
function inertia(E,l,affine){
 let lambda=I(E,1000000),diag=Array.from({length:6200},()=>zero),off=[],minK=null;
 for(let i=0;i<6200;i++){let x=nodes[i],y=nodes[i+1],h=I(y-x,U),p=pot[i][l?1:0].lo.map((v,j)=>add(sub(v,lambda),reserve(j?y:x)));
 if(l){let r=I(BigInt(l*(l+1))*U*U,2n*y*y),t=affine?I(BigInt(l*(l+1))*U*U*(3n*y-2n*x),2n*y**3n):r;p=[add(p[0],t),add(p[1],r)]}
 p=p.map(a=>[a[0],a[0]]);
 let K=add(div(I(9,2),sq(h)),[mn(p.map(a=>a[0])),mn(p.map(a=>a[0]))])[0];ck(K>0n,'K');if(minK===null||K<minK)minK=K;
 // p-p²/K in Bernstein degree2: elevate linear p by multiplying constant degree1.
 let m=prod(p,[one,one]).map((v,j)=>sub(v,div(prod(p,p)[j],[K,K]))),L=[one,zero],R=[zero,one],kin=div(I(1,2),h);
 let entry=(u,v,s)=>add(bint(prod(prod(u,v),m),h),sc(kin,s));
 let LL=entry(L,L,1),LR=entry(L,R,-1),RR=entry(R,R,1);
 if(i){diag[i-1]=add(diag[i-1],LL);off.push(LR)}diag[i]=add(diag[i],RR)
 }
 let piv=diag.at(-1),negative=0,minAbs=null;for(let i=6199;i>=0;i--){ck(piv[0]>0n||piv[1]<0n,'LDL zero');if(piv[1]<0n)negative++;let a=piv[1]<0n?-piv[1]:piv[0];if(minAbs===null||a<minAbs)minAbs=a;if(i){let [a,b]=off[i-1],s=[a<=0n&&b>=0n?0n:F(mn([a*a,b*b]),S),C(mx([a*a,b*b]),S)],d=piv[0]>0n?div(s,piv):neg(div(s,neg(piv)));piv=sub(diag[i-1],d)}}
 return {E,l,affine,pivots:6200,negative,minAbs:String(minAbs),minK:String(minK)};
}
let counts=[];for(let a of author.counts){let c=inertia(a.e,a.l,a.affine);ck(c.negative===a.negative,'inertia count');counts.push(c)}
function physical(s,p,auth){let P={s:s.map(BigInt),p:p.map(BigInt)};for(let v of Object.values(P))ck(v.length===6201&&v[0]===0n&&v.at(-1)===0n&&v.every(x=>x>=0n),'profile');let hat=(a,i)=>[I(P[a][i],Q),I(P[a][i+1],Q)],dens=(a,b,i)=>prod(hat(a,i),hat(b,i));
function onebody(a,l){let N=0n,kin=zero,potential=zero,cent=zero;for(let i=0;i<6200;i++){let x=nodes[i],y=nodes[i+1],h=y-x,len=I(h,U),f=P[a],d=dens(a,a,i);
N+=2n*h*(f[i]*f[i]+f[i]*f[i+1]+f[i+1]*f[i+1]);kin=add(kin,I((f[i+1]-f[i])**2n*U,2n*h*Q*Q));potential=add(potential,covered(d,pot[i][l],len));if(l){if(!x)cent=add(cent,I(f[i+1]**2n*U,h*Q*Q));else cent=add(cent,covered(d,rec(x,y,2),len))}}
return {N:I(N,6n*U*Q*Q),numerator:N,H:add(add(kin,potential),cent),kin,pot:potential,cent}}
function kernel(a,b,c,d,l){let f0=zero,g0=zero,J=zero;for(let i=0;i<6200;i++){let x=nodes[i],y=nodes[i+1],h=y-x,len=I(h,U),f=dens(a,b,i),g=dens(c,d,i),r=[one];for(let k=0;k<l;k++)r=prod(r,[I(x,U),I(y,U)]);let pf=primitive(prod(f,r),len,f0),pg=primitive(prod(g,r),len,g0);
if(!x)J=add(J,I(2n*h*P[a][1]*P[b][1]*P[c][1]*P[d][1],U*Q**4n*5n*BigInt(l+3)));else{let rc=rec(x,y,l+1);J=add(J,add(covered(prod(f,pg),rc,len),covered(prod(g,pf),rc,len)))}
f0=pf.at(-1);g0=pg.at(-1)}
return {value:J,cumF:f0,cumG:g0}}
let hs=onebody('s',0),hp=onebody('p',1),J=kernel('s','s','p','p',0),K=kernel('s','p','s','p',1),den=mul(hs.N,hp.N),direct=div(J.value,den),exchange=sc(div(K.value,den),1,3),oneS=div(hs.H,hs.N),oneP=div(hp.H,hp.N),directOnly=sum([oneS,oneP,direct]),triplet=sub(directOnly,exchange),singlet=add(directOnly,exchange);
function inside(a,b,label){let d=10n**20n;ck(BigInt(b[0])*d<=a[0]&&a[1]<=BigInt(b[1])*d,label)}
for(let [k,o]of [['hs',hs],['hp',hp]]){ck(String(o.numerator)===auth[k].numerator,'norm');for(let z of ['N','H','kin','pot','cent'])inside(o[z],auth[k][z],k+z)}
for(let [k,o]of [['J',J],['K',K]])for(let z of ['value','cumF','cumG'])inside(o[z],auth[k][z],k+z);
for(let [k,v]of Object.entries({direct,exchange,oneS,oneP,triplet,singlet}))inside(v,auth[k],k);
let ticks=Object.fromEntries(Object.entries({triplet,singlet,directOnly,exchange}).map(([k,v])=>[k,[F(v[0]*T,S),C(v[1]*T,S)]]));for(let k in ticks)ck(ticks[k].map(String).join()===auth.ticks[k].join(),'ticks '+k);
return {hs,hp,J,K,direct,exchange,oneS,oneP,triplet,singlet,ticks,Gram:[[den,zero],[zero,den]],Hmatrix:[[mul(directOnly,den),mul(exchange,den)],[mul(exchange,den),mul(directOnly,den)]]}
}
let prior=physical(old,old.map((v,i)=>String(BigInt(v)*nodes[i]/U)),author.prior),donor=physical(s0,p0,author.donor);
let ut=donor.ticks.triplet[1],us=donor.ticks.singlet[1],a=-564422000000n,c=-422373000000n,other=mn([a-320000000000n,2n*c]),L2=mn([a-274605000000n,2n*c]),L1even=2n*c,ion=-665890000000n;
return JSON.parse(JSON.stringify({scale:S,counts,prior,donor,sourceOnly:{a,c,other,L2,L1even},gates:{tripletGain:-837300983318n-ut,oldSameTrialGain:prior.ticks.triplet[0]-ut,tripletIon:ion-ut,singletIon:ion-us,orbitalMargin:other-ut,L2Margin:L2-ut,L1evenMargin:L1even-ut}},(_,v)=>typeof v==='bigint'?String(v):v))
}
if(typeof module!=='undefined'&&require.main===module){let fs=require('fs'),r=x=>JSON.parse(fs.readFileSync(x));console.log(JSON.stringify(audit(r('donor-s.json'),r('donor-p.json').q,r('old-q.json').q,r('rows.json')),null,2))}
