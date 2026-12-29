function audit(profile,author){
const S=10n**50n,U=4000n,Q=10n**12n,T=10n**12n,F=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),C=(a,b)=>-F(-a,b),I=(a,b=1n)=>[F(BigInt(a)*S,BigInt(b)),C(BigInt(a)*S,BigInt(b))],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),mn=a=>a.reduce((x,y)=>x<y?x:y),mx=a=>a.reduce((x,y)=>x>y?x:y),mul=(a,b)=>{let t=a.flatMap(x=>b.map(y=>x*y));return[F(mn(t),S),C(mx(t),S)]},div=(a,b)=>{if(b[0]<=0n)throw Error('den');let t=a.flatMap(x=>b.map(y=>[F(x*S,y),C(x*S,y)]));return[mn(t.map(x=>x[0])),mx(t.map(x=>x[1]))]},sc=(a,n,d=1n)=>mul(a,I(n,d)),zero=I(0),one=I(1),ck=(x,m)=>{if(!x)throw Error(m)},sum=a=>a.reduce(add,zero);
function exp(x){if(x[0]>=130n*S){ck(5n**130n>2n**130n*S,'tail');return [0n,1n]}let k=0;while(x[1]>S/8n){x=sc(x,1,2);k++}let t=one,s=one;for(let j=1;j<=48;j++){t=sc(mul(t,x),1,j);s=add(s,t)}let tail=div(sc(mul(t,x),1,49),sub(one,sc(x,1,50))),v=div(one,[s[0],s[1]+tail[1]]);while(k--)v=mul(v,v);return v}
let nodes=[0n];while(nodes.at(-1)<160000n){let x=nodes.at(-1);nodes.push(x+(x<16000n?5n:x<32000n?10n:x<64000n?40n:160n))}ck(nodes.length===6201&&nodes.at(-1)===160000n,'grid');
let p={s:profile.separate.s.map(BigInt),p:profile.separate.p.map(BigInt)};p.t=p.s.map((v,i)=>v*nodes[i]/U);ck(JSON.stringify(p.t.map(String))===JSON.stringify(author.t),'t');for(let v of Object.values(p))ck(v.length===6201&&v[0]===0n&&v.at(-1)===0n&&v.every(x=>x>=0n),'profile');
const choose=(n,k)=>{let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a},prod=(a,b)=>{let m=a.length-1,n=b.length-1,r=Array.from({length:m+n+1},()=>zero);for(let i=0;i<=m;i++)for(let j=0;j<=n;j++)r[i+j]=add(r[i+j],sc(mul(a[i],b[j]),choose(m,i)*choose(n,j),choose(m+n,i+j)));return r},integ=a=>sc(sum(a),1,a.length),hat=(a,i)=>[I(p[a][i],Q),I(p[a][i+1],Q)],dens=(a,b,i)=>prod(hat(a,i),hat(b,i));
function bint(poly,len){return mul(integ(poly),len)}
function primitive(poly,len,cum){let r=[cum],n=poly.length;for(let i=0;i<n;i++)r.push(add(r[i],sc(mul(poly[i],len),1,n)));return r}
function rec(x,y,k){let L=I(U**BigInt(k),x**BigInt(k)),R=I(U**BigInt(k),y**BigInt(k)),m=I((2n*U)**BigInt(k),(x+y)**BigInt(k)),d=sc(m,BigInt(k)*(y-x),x+y);return {lo:[add(m,d),sub(m,d)],hi:[L,R]}}
let A=[2653n,3120n],Z=[13325n,-1574n],values=nodes.map(r=>A.map(a=>exp(I(a*r*r,1000n*U*U))));
let pot=nodes.slice(0,-1).map((x,i)=>{let y=nodes[i+1],h=y-x;return A.map((a,l)=>{let a0=sc(values[i][l],Z[l],1000),a1=sc(values[i+1][l],Z[l],1000),err=sc(mul(add(I(4n*a*a*y*y,1000000n*U*U),I(2n*a,1000)),values[i][l]),(Z[l]<0n?-Z[l]:Z[l])*h*h,8000n*U*U)[1],lo=[[a0[0]-err,a0[0]-err],[a1[0]-err,a1[0]-err]],hi=[[a0[1]+err,a0[1]+err],[a1[1]+err,a1[1]+err]];if(x){for(let j=0;j<2;j++){let r=j?y:x,n=I(-2n*U,r),t=I(8n*r*U-8n*U*(x+y),(x+y)**2n);lo[j]=add(lo[j],n);hi[j]=add(hi[j],t)}}return {lo,hi}})});
function covered(d,r,len){return [bint(prod(d,r.lo),len)[0],bint(prod(d,r.hi),len)[1]]}
function onebody(a,b,l){let N=0n,kin=zero,potential=zero,cent=zero;for(let i=0;i<6200;i++){let x=nodes[i],y=nodes[i+1],h=y-x,len=I(h,U),f=p[a],g=p[b],d=dens(a,b,i);
N+=h*(2n*f[i]*g[i]+f[i]*g[i+1]+f[i+1]*g[i]+2n*f[i+1]*g[i+1]);kin=add(kin,I((f[i+1]-f[i])*(g[i+1]-g[i])*U,2n*h*Q*Q));potential=add(potential,covered(d,pot[i][l],len));if(!x){potential=add(potential,I(-f[i+1]*g[i+1],Q*Q));if(l)cent=add(cent,I(f[i+1]*g[i+1]*U,h*Q*Q))}else if(l)cent=add(cent,covered(d,rec(x,y,2),len))}
return {N:I(N,6n*U*Q*Q),numerator:N,H:add(add(kin,potential),cent),kin,pot:potential,cent}}
function kernel(a,b,c,d,l){let f0=zero,g0=zero,J=zero;for(let i=0;i<6200;i++){let x=nodes[i],y=nodes[i+1],h=y-x,len=I(h,U),f=dens(a,b,i),g=dens(c,d,i),r=[one];for(let k=0;k<l;k++)r=prod(r,[I(x,U),I(y,U)]);let pf=primitive(prod(f,r),len,f0),pg=primitive(prod(g,r),len,g0);
if(!x)J=add(J,I(2n*h*p[a][1]*p[b][1]*p[c][1]*p[d][1],U*Q**4n*5n*BigInt(l+3)));else{let rc=rec(x,y,l+1);J=add(J,add(covered(prod(f,pg),rc,len),covered(prod(g,pf),rc,len)))}
f0=pf.at(-1);g0=pg.at(-1)}
return {value:J,cumF:f0,cumG:g0}}
let H={ss:onebody('s','s',0),pp:onebody('p','p',1),tt:onebody('t','t',0),st:onebody('s','t',0)},K={};for(let [a,b,c,d,l]of [['s','s','s','s',0],['p','p','p','p',0],['p','p','p','p',2],['s','p','s','p',1],['s','t','s','t',0],['p','t','p','t',1],['t','t','t','t',0],['s','s','s','t',0],['s','p','p','t',1],['s','s','t','t',0]])K[a+b+'_'+c+d+'_'+l]=kernel(a,b,c,d,l);
function inside(a,b,label){const s=10n**15n;ck(BigInt(b[0])*s<=a[0]&&a[1]<=BigInt(b[1])*s,label)}
for(let k in H){ck(String(H[k].numerator)===author.onebody[k].numerator,'mass');for(let z of ['N','H','kin','pot','cent'])inside(H[k][z],author.onebody[k][z],'onebody '+k+z)}
for(let k in K)for(let z of ['value','cumF','cumG'])inside(K[k][z],author.kernels[k][z],'kernel '+k+z);
// Original coarser positive-cell bounds for l=1,2 and identical old l=0 upper re-evaluation.
function coarse(a,b,l){let lo=zero,hi=zero,ansL=zero,ansU=zero;for(let i=0;i<6200;i++){let x=nodes[i],y=nodes[i+1],h=y-x,len=I(h,U),mass=bint(dens(a,b,i),len);
if(!x){let z=I(2n*h*(p[a][1]*p[b][1])**2n,U*Q**4n*5n*BigInt(l+3));ansL=add(ansL,z);ansU=add(ansU,z)}else{
let lx=I(x**BigInt(l),U**BigInt(l)),ly=I(y**BigInt(l),U**BigInt(l)),ix=I(U,x),iy=I(U**BigInt(l+1),y**BigInt(l+1)),j=I(U**BigInt(l+1),x**BigInt(l+1));
ansL=add(ansL,mul(add(sc(mul(mass,lo),2),mul(mul(mass,mass),lx)),iy));ansU=add(ansU,add(sc(mul(mul(mass,hi),j),2),mul(mul(mass,mass),ix)))}
lo=add(lo,mul(mass,I(x**BigInt(l),U**BigInt(l))));hi=add(hi,mul(mass,I(y**BigInt(l),U**BigInt(l))))}
return [ansL[0],ansU[1]]}
let ns=H.ss.N,np=H.pp.N,nt=H.tt.N,o=H.st.N,hs=H.ss.H,hp=H.pp.H,ht=H.tt.H,hst=H.st.H,J=k=>K[k].value;
function matrices(mode,coarseOld=false){
let G=[[mul(ns,ns),zero,zero],[zero,sc(mul(np,np),1,3),zero],[zero,zero,zero]],M=G.map(r=>r.map(()=>zero)),set=(A,i,j,v)=>A[i][j]=A[j][i]=v;
set(M,0,0,add(sc(mul(hs,ns),2),J('ss_ss_0')));set(M,1,1,add(sc(add(sc(mul(hp,np),2),J('pp_pp_0')),1,3),sc(coarseOld?coarse('p','p',2):J('pp_pp_2'),2,15)));set(M,0,1,sc(coarseOld?coarse('s','p',1):J('sp_sp_1'),1,3));
if(mode==='double'){set(G,0,2,mul(o,o));set(G,2,2,mul(nt,nt));set(M,0,2,add(sc(mul(hst,o),2),J('st_st_0')));set(M,1,2,sc(J('pt_pt_1'),1,3));set(M,2,2,add(sc(mul(ht,nt),2),J('tt_tt_0')))}
else{set(G,0,2,sc(mul(ns,o),2));set(G,2,2,sc(add(mul(ns,nt),mul(o,o)),2));set(M,0,2,sc(sum([mul(hs,o),mul(hst,ns),J('ss_st_0')]),2));set(M,1,2,sc(J('sp_pt_1'),2,3));set(M,2,2,sum([sc(add(mul(hs,nt),mul(ht,ns)),2),sc(mul(hst,o),4),sc(add(J('ss_tt_0'),J('st_st_0')),2)]))}
return {G,H:M}}
function ray(M,q){let N=zero,H=zero;for(let i=0;i<3;i++)for(let j=0;j<3;j++){N=add(N,sc(M.G[i][j],q[i]*q[j]));H=add(H,sc(M.H[i][j],q[i]*q[j]))}let E=div(H,N);return {N,H,E,ticks:[F(E[0]*T,S),C(E[1]*T,S)]}}
function fit(M){let mid=a=>Number(a[0]+a[1])/Number(2n*S),G=M.G.map(r=>r.map(mid)),H=M.H.map(r=>r.map(mid)),L=Array.from({length:3},()=>Array(3).fill(0));for(let i=0;i<3;i++)for(let j=0;j<=i;j++){let x=G[i][j];for(let k=0;k<j;k++)x-=L[i][k]*L[j][k];L[i][j]=i===j?Math.sqrt(x):x/L[j][j]}
let inv=Array.from({length:3},()=>Array(3).fill(0));for(let j=0;j<3;j++)for(let i=0;i<3;i++){let x=i===j?1:0;for(let k=0;k<i;k++)x-=L[i][k]*inv[k][j];inv[i][j]=x/L[i][i]}let W=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>inv[i].reduce((s,x,k)=>s+x*H[k].reduce((t,y,l)=>t+y*inv[j][l],0),0))),shift=Math.max(...W.map(r=>r.reduce((a,x)=>a+Math.abs(x),0)))+1,y=[1,0,0];
for(let z=0;z<100;z++){let v=y.map((x,i)=>shift*x-W[i].reduce((s,a,j)=>s+a*y[j],0)),n=Math.hypot(...v);y=v.map(x=>x/n)}
return {q:Array.from({length:3},(_,i)=>Math.round(y.reduce((s,x,j)=>s+x*inv[j][i],0)*1e12)),shift,steps:100}}
let arms={};for(let k of ['double','single']){let M=matrices(k),r=author.arms[k];for(let i=0;i<3;i++)for(let j=0;j<3;j++)inside(M.G[i][j],r.G[i][j],'G'+k);let proposal=fit(M);ck(JSON.stringify(proposal.q)===JSON.stringify(r.q)&&Math.abs(proposal.shift-r.shift)<1e-10,'proposal');let R=ray(M,r.q.map(BigInt));for(let x of ['N','H','E'])inside(R[x],r[x=== 'H'?'H':x],x+' ray');arms[k]={G:M.G,Hmatrix:M.H,proposal,N:R.N,Hnum:R.H,E:R.E,ticks:R.ticks}}
let oldQ=[H.pp.numerator*1000000n,H.ss.numerator*(-472485n),0n],old=ray(matrices('double'),oldQ),oldCoarse=ray(matrices('double',true),oldQ);
ck(old.ticks.map(String).join()===author.oldRay.ticks.join(),'old ticks');ck(oldCoarse.ticks[1]===-993984351154n,'old original upper');
return JSON.parse(JSON.stringify({scale:S,onebody:H,kernels:K,arms,old,oldCoarse},(_,x)=>typeof x==='bigint'?String(x):x))
}
if(typeof module!=='undefined'&&require.main===module){let fs=require('fs');console.log(JSON.stringify(audit(JSON.parse(fs.readFileSync('prior-profiles.json')),JSON.parse(fs.readFileSync('rows.json'))),null,2))}
