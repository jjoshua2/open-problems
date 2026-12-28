// Fixed source and exact q; no re-fit. Inputs = source/table/rows/q immutable strings.
function replay(inputs, priorRows, table, source){
let data=JSON.parse(inputs),rows=JSON.parse(priorRows),src=JSON.parse(source),q=data.q;if(src.instance_id!=="Atom/Na_q0_s1_none_ccecp"||src.params.core_electrons!==10||src.n_electrons!==1||src.params.N_up!==1||src.params.N_dn!==0)throw Error("source");
let section=table.slice(table.indexOf("Na nelec")).split(/\n[A-Z][a-z]?\s+nelec/)[0].trim().split("\n").map(x=>x.trim().split(/\s+/).join(" ")).join("\n");if(section!=="Na nelec 10\nNa ul\n1 4.311678 1.000000\n3 1.925689 4.311678\n2 1.549498 -2.083137\nNa S\n2 5.377666 6.234064\n2 1.408414 9.075931\nNa P\n2 1.379949 3.232724\n2 0.862453 2.494079")throw Error("literal");
let nodes=[];for(let x=0;x<=160000;){nodes.push(x);if(x===160000)break;x+=x<16000?5:x<32000?10:x<64000?40:160}let z={cells:nodes.slice(1).map((x,i)=>({i0:nodes[i],i1:x}))};
function obs(z,q,rows){
 const T=10n**12n,U=4000n,ce=(a,b)=>a>=0n?(a+b-1n)/b:a/b,fl=(a,b)=>-ce(-a,b),root=n=>{if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}},sqrtUp=(n,d)=>{let k=root(n*T*T/d);return k*k*d<n*T*T?k+1n:k};
 const a=q[0].map(BigInt),b=q[1].map(BigInt),Ns=BigInt(rows.u[0].N),Np=BigInt(rows.u[1].N),L=[BigInt(rows.r[1][0].x)*1000000n,BigInt(rows.r[1][2].x)*1000000n],P=[BigInt(rows.r[1][1].x)*1000000n,BigInt(rows.r[1][3].x)*1000000n],E=rows.u.map(v=>BigInt(v.upper12)),d=E.map((v,i)=>sqrtUp(2n*(v-L[i]),P[i]-L[i])),N=[Ns,Np];if(a.some(x=>x<0n)||b.some(x=>x<0n))throw Error("positive q");let k=root(Ns*Np),ku=k+(k*k<Ns*Np?1n:0n),mass=[0n,0n];for(let i=0;i<z.cells.length;i++){let {i0,i1}=z.cells[i];if(i0>=60000&&i1<=64000){for(let j=0;j<2;j++){let v=j?b:a;mass[j]+=BigInt(i1-i0)*(v[i]**2n+v[i]*v[i+1]+v[i+1]**2n)}}}let amp=mass.map((m,j)=>sqrtUp(m,N[j])+d[j]);let gL=L[1]-E[0],gU=E[1]-L[0];return {L:L.map(String),P:P.map(String),E:E.map(String),d:d.map(String),mass:mass.map(String),amp:amp.map(String),gL:String(gL),gU:String(gU),rows:[16,24,32].map(A=>{let raw=0n;for(let i=0;i<z.cells.length;i++){let {i0,i1}=z.cells[i],x=BigInt(i0),h=BigInt(i1-i0),C0=a[i]*b[i],da=a[i+1]-a[i],db=b[i+1]-b[i],C1=a[i]*db+b[i]*da,C2=da*db,rx=i0>=A*4000?BigInt(A)*U:x,dr=i0>=A*4000?0n:h;raw+=h*(12n*rx*C0+6n*(rx*C1+dr*C0)+4n*(rx*C2+dr*C1)+3n*dr*C2)}let lo=fl(raw*T,4n*U*ku),hi=ce(raw*T,4n*U*k),err=BigInt(A)*(d[0]+d[1]),tail=ce(amp[0]*amp[1]*400n,169n*T),ml=lo-err,mu=hi+err+tail;if(ml<=0n)throw Error("zero");return {A,raw:String(raw),trial:[String(lo),String(hi)],err:String(err),tail:String(tail),M:[String(ml),String(mu)],osc:[String(fl(2n*gL*ml*ml,3n*T*T)),String(ce(2n*gU*mu*mu,3n*T*T))]}})}
}
let res=obs(z,q,{u:rows.upper,r:rows.bounds}),control=obs(z,q,{u:rows.upper,r:[rows.bounds[0],rows.bounds[0]]});
let T=10n**12n;for(let j=0;j<2;j++){let e=BigInt(res.E[j]);let a2=j===0?80000000000n:31250000000n;if((-e-a2)*15n<=T+1n)throw Error("tail margin");}
// Prior full form fsum code, fixed channel coefficients.
let Fcalc=(function(){function independent(channel,q,prior){
const S=10n**40n,T=10n**12n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b,abs=a=>a<0n?-a:a,plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],mul=(a,b)=>{let p=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((x,y)=>x<y?-1:x>y?1:0);return[fl(p[0],S),ce(p[3],S)]};
function dec(v){let sg=v[0]==='-'?-1n:1n,[a,b='']=v.replace('-','').split('.');return sg*BigInt(a+b)*S/10n**BigInt(b.length)}
function root(n){let l=0n,u=1n<<BigInt((n.toString(2).length+2)>>1);while(u-l>1n){let m=(l+u)>>1n;if(m*m<=n)l=m;else u=m}return l}
function ep(n){if(n>=160n*S)return[0n,1n];let H=0,d=1n;while(n*8n>S*d){d*=2n;H++}let y=[fl(n,d),ce(n,d)],v=[S,S],sum=[S,S];for(let k=1;k<=36;k++){let p=mul(v,y);v=[fl(p[0],BigInt(k)),ce(p[1],BigInt(k))];sum=plus(sum,v)}
let next=ce(v[1]*y[1],37n*S),tail=ce(next*8n,7n),l=fl(S*S,sum[1]+tail),u=ce(S*S,sum[0]);for(let k=0;k<H;k++){l=fl(l*l,S);u=ce(u*u,S)}return[l,u]}
let terms=channel.map(z=>z.map(dec)),nodes=[];for(let k=0;k<=160000;){nodes.push(k);if(k===160000)break;k+=k<16000?5:k<32000?10:k<64000?40:160}
q=q.map(BigInt);if(q.length!==nodes.length||q[0]||q.at(-1))throw Error('grid');
let C=terms.reduce((z,[a,c])=>z+ce(abs(c)*S,2n*a),0n),exp1=ep(S),tt=terms.map(([a,c])=>{let R=nodes.map(x=>BigInt(x)**2n*S/16000000n),X=R.map(z=>[fl(z*a,S),ce(z*a,S)]),v=X.map(([l,u],i)=>mul([R[i],R[i]],[ep(u)[0],ep(l)[1]])),critical=ce(exp1[1]*S,a);return{a,c,R,X,v,critical}});
let Z=0n,L=0n,U=0n,K=0n;
for(let i=nodes.length-2;i>=0;i--){let W=[0n,0n];for(let z of tt){let lo=min(z.v[i][0],z.v[i+1][0]),hi=max(z.v[i][1],z.v[i+1][1]);if(z.X[i][0]<=S&&z.X[i+1][1]>=S)hi=max(hi,z.critical);W=plus(W,mul([z.c,z.c],[lo,hi]))}
let a=q[i],b=q[i+1],n=BigInt(nodes[i+1]-nodes[i])*(a*a+a*b+b*b);Z+=n;L+=n*W[0];U+=n*W[1];K+=n*max(abs(W[0]),abs(W[1]))**2n}
let M=[fl(L,Z),ce(U,Z)],norm2=ce(K,Z*S),r=root(norm2*S),norm=r*r===norm2*S?r:r+1n;
function calc(res){let d=BigInt(res.d[0])*S/T,err=ce(2n*d*norm,S)+ce(C*d*d,S*S),un=ce(2n*C*d,S);
let F=(m,e)=>[fl((3n*S+2n*(m[0]-e))*T,3n*S),ce((3n*S+2n*(m[1]+e))*T,3n*S)];
let a=F(M,err),u=F(M,un),cr=F([0n,0n],C);
function rows(f){return res.rows.map(r=>{let [l,h]=f,[x,y]=r.osc.map(BigInt);if(l<=0n)return{A:r.A,F:f,qualified:false};let first=[fl(x*T,h),min(T,ce(y*T,l))],tail=[max(0n,l-y),max(0n,h-x)],gap=BigInt(res.P[1])-BigInt(res.E[0]);if(gap<=0n)throw Error('gap');return{A:r.A,F:f,first,tail,tailFrac:[T-first[1],T-first[0]],radialNorm:ce(3n*tail[1]*T,2n*gap),primary:first[0]>=700000000000n,positive:tail[0]>=10000000000n,tailPass:T-first[0]<=300000000000n}})}
return{err,un,F:a,Fu:u,Fc:cr,rows:rows(a),uniformRows:rows(u),crudeRows:rows(cr)}
}
return JSON.parse(JSON.stringify({Z,C,M,norm2,res:calc(prior.res),control:calc(prior.control)},(k,v)=>typeof v==='bigint'?String(v):v))
}return independent;})();
let F=Fcalc([["1.379949","3.232724"],[".862453","2.494079"],["5.377666","-6.234064"],["1.408414","-9.075931"]],q[0],{res,control});
let f=(function(){function peer(q,res,Fbounds,aS,mode="best",loose=false){
const abs=x=>x<0n?-x:x,gcd=(x,y)=>{x=abs(x);y=abs(y);while(y)[x,y]=[y,x%y];return x},R=(x,y=1n)=>{x=BigInt(x);y=BigInt(y);if(y<0n){x=-x;y=-y}const g=gcd(x,y);return[x/g,y/g]},add=(x,y)=>R(x[0]*y[1]+x[1]*y[0],x[1]*y[1]),neg=x=>R(-x[0],x[1]),sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>R(x[0]*y[0],x[1]*y[1]),div=(x,y)=>R(x[0]*y[1],x[1]*y[0]),sq=x=>mul(x,x),cmp=(x,y)=>x[0]*y[1]-x[1]*y[0],min=(...a)=>a.reduce((x,y)=>cmp(x,y)<=0n?x:y),max=(...a)=>a.reduce((x,y)=>cmp(x,y)>=0n?x:y),T=10n**12n,S=10n**50n,U=4000n,Z=R(0),O=R(1);
const fl=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),ce=(n,d)=>-fl(-n,d),ticks=(l,h)=>[String(fl(l[0]*T,l[1])),String(ce(h[0]*T,h[1]))];
function isqrt(n){if(n<2n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2)),b;while((b=(a+n/a)>>1n)<a)a=b;return a}
function root(x){let n=isqrt(x[0]*S*S/x[1]);return R(n*n*x[1]===x[0]*S*S?n:n+1n,S)}
// Positive series reciprocal (not alternating halving); 180 terms valid for all nonnegative x.
function expUp(x){let t=O,s=O;for(let k=1;k<=180;k++){t=div(mul(t,x),R(k));s=add(s,t)}return div(O,s)}
function C(n,k){let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a}
let grid=[];for(let x=0;x<=160000;){grid.push(BigInt(x));if(x===160000)break;x+=x<16000?5:x<32000?10:x<64000?40:160}
q=q.map(BigInt);if(q.length!==grid.length||q[0]||q.at(-1))throw Error("grid");
const total=(p,A)=>{let sum=0n;for(let j=0;j<q.length-1;j++){
const h=grid[j+1]-grid[j],x=grid[j]<A*U?grid[j]:A*U,y=grid[j+1]<A*U?grid[j+1]:A*U,dq=q[j+1]-q[j],dr=y-x,qq=[q[j]**2n,2n*q[j]*dq,dq*dq];for(let i=0;i<3;i++)for(let k=0;k<=p;k++){let den=BigInt(i+k+1);if(420n%den)throw Error("monom den");sum+=h*(420n/den)*qq[i]*C(p,k)*x**BigInt(p-k)*dr**BigInt(k)}
}return sum};
let N=total(0,16n)/140n;let d=R(res.d[0],T),eps=root(div(sq(d),R(2))),amp=R(res.amp[0],T),as=R(...aS),F=Fbounds.map(x=>R(x,T)),a=R(T,res.gU),b=R(T,res.gL),c=R(T,BigInt(res.P[1])-BigInt(res.E[0]));
if(cmp(a,c)<=0n||cmp(a,b)>0n||cmp(F[0],Z)<=0n)throw Error("pole");
return res.rows.map(rr=>{let A=BigInt(rr.A),raw=[total(2,A),total(4,A)],Q2=R(3n*raw[0],420n*U**2n*N),Q4=R(3n*raw[1],420n*U**4n*N),weightedErr=add(mul(R(2),mul(d,root(Q4))),sq(mul(R(A),d))),uniformErr=mul(R(A*A),eps),error=mode==="uniform"?uniformErr:mode==="weighted"?weightedErr:min(weightedErr,uniformErr);
const inv=div(O,mul(R(2),as)),baseTail=mul(sq(amp),mul(R(2),mul(sq(inv),add(R(A),inv)))),tail=loose?baseTail:mul(baseTail,expUp(mul(R(2n*(A-16n)),as)));
let ML=mul(R(2,3),max(Z,sub(Q2,error))),MU=mul(R(2,3),add(add(Q2,error),tail)),MUt=mul(R(2,3),add(add(Q2,error),baseTail)),[fL,fU]=rr.osc.map(x=>R(x,T));
let firstL=mul(fL,sq(a)),fCap=min(fU,F[1]),allU=mul(F[1],sq(b)),splitU=add(mul(sub(F[1],fCap),sq(c)),mul(fCap,sq(b))),momentU=mul(MU,b),jensen=div(sq(ML),F[1]),cap=min(fCap,div(MU,a)),dualU=min(add(mul(sub(F[1],cap),sq(c)),mul(cap,sq(b))),add(mul(MU,c),mul(cap,mul(b,sub(b,c)))));
if(cmp(F[1],fL)<=0n)throw Error("denom");let lambda=max(Z,min(c,div(sub(ML,mul(fL,a)),sub(F[1],fL)))),dualL=add(mul(fL,sq(a)),mul(lambda,sub(mul(R(2),sub(ML,mul(fL,a))),mul(lambda,sub(F[1],fL))))),L=max(firstL,jensen,dualL),H=min(splitU,momentU,dualU),width=sub(H,L),oldW=sub(splitU,firstL);
return {A:Number(A),raw:raw.map(String),N:String(N),Q2:Q2.map(String),Q4:Q4.map(String),weightedErr:ticks(weightedErr,weightedErr),uniformErr:ticks(uniformErr,uniformErr),tail:ticks(tail,tail),tailLoose:ticks(baseTail,baseTail),moment:ticks(ML,MU),momentLooseUpper:ticks(MUt,MUt)[1],first:ticks(firstL,mul(fU,sq(b))),allWeight:ticks(Z,allU),split:ticks(firstL,splitU),momentOnly:ticks(jensen,momentU),dual:ticks(dualL,dualU),combined:ticks(L,H),lambda:lambda.map(String),upperGain:ticks(div(sub(splitU,H),splitU),div(sub(splitU,H),splitU))[0],widthGain:ticks(div(sub(oldW,width),oldW),div(sub(oldW,width),oldW))[0],widthRatio:ticks(div(width,L),div(width,L))[1]};});
}
return peer;})(),generic=JSON.parse(JSON.stringify(res));generic.P[1]=generic.P[0];
let pol={best:f(q[0],res,F.res.F,[2,5]),uniform:f(q[0],res,F.res.F,[2,5],"uniform"),weighted:f(q[0],res,F.res.F,[2,5],"weighted"),loose:f(q[0],res,F.res.F,[2,5],"best",true),FUniform:f(q[0],res,F.res.Fu,[2,5]),constant:f(q[0],control,F.control.F,[2,5]),genericPole:f(q[0],generic,F.res.F,[2,5])};
return {obs:{res,control},F,pol}
}return replay;