function audit(prior,CG,arms){
const S=10n**50n,B=1000000n,L=51,fl=(a,b)=>{if(b<0n){a=-a;b=-b}let q=a/b;return a<0n&&a%b!==0n?q-1n:q},ce=(a,b)=>-fl(-a,b),I=(a,b=1)=>[fl(BigInt(a)*S,BigInt(b)),ce(BigInt(a)*S,BigInt(b))],A=(a,b)=>[a[0]+b[0],a[1]+b[1]],N=a=>[-a[1],-a[0]],D=(a,b)=>A(a,N(b)),C=(a,n,d=1n)=>n>=0n?[fl(a[0]*n,d),ce(a[1]*n,d)]:[fl(a[1]*n,d),ce(a[0]*n,d)],M=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return [fl(p.reduce((x,y)=>x<y?x:y),S),ce(p.reduce((x,y)=>x>y?x:y),S)]},sum=a=>a.reduce(A,I(0)),sq=a=>{let x=a[0]**2n,y=a[1]**2n;return [fl(a[0]<=0n&&a[1]>=0n?0n:x<y?x:y,S),ce(x>y?x:y,S)]},zero=I(0),one=I(1);
function atan(q){let lo=0n,hi=0n;for(let i=0;i<100;i++){let d=BigInt(2*i+1)*BigInt(q)**BigInt(2*i+1),v=I(1n,d);if(i%2){lo-=v[1];hi-=v[0]}else{lo+=v[0];hi+=v[1]}}return [lo,hi+ce(S,201n*BigInt(q)**201n)]}
let pi=D(C(atan(5),16n),C(atan(239),4n));
function sinAt(x){let v=[x,x],term=v,r=v,xx=M(v,v);for(let j=1;j<=60;j++){term=C(M(term,xx),1n,BigInt(2*j*(2*j+1)));r=j%2?D(r,term):A(r,term)}let tail=C(M(term,xx),1n,122n*123n);return[r[0]-tail[1],r[1]]}
let ss=[];for(let i=0;i<=26;i++){if(i===0)ss.push(zero);else if(i===26)ss.push(one);else{let x=C(pi,BigInt(i),52n);ss.push([sinAt(x[0])[0],sinAt(x[1])[1]])}}
function sint(k){k=((k%104)+104)%104;let sign=k>52?-1n:1n;if(k>52)k=104-k;if(k>26)k=52-k;return C(ss[k],sign)}
let v=Array.from({length:L},(_,i)=>Array.from({length:25},(_,k)=>sint((i+1)*(k+1))));let P=Array.from({length:L},(_,i)=>Array.from({length:L},(_,j)=>C(sum(v[i].map((x,k)=>M(x,v[j][k]))),1n,26n))),mu=P.map((row,i)=>row[i]),cov=P.map((row,i)=>row.map((x,j)=>D(i===j?mu[i]:zero,sq(x))));let tr=sum(mu);if(tr[0]>25n*S||tr[1]<25n*S)throw Error("N");
const X=prior.find(x=>x.label==="nonlocal3").Q.map(r=>r.map(BigInt));if(X.length!==L||X.some(r=>r.length!==L||r.reduce((a,b)=>a+b,0n)!==0n))throw Error("A");
function expneg(n,d){let x=I(n,d),t=one,p=one;for(let j=1;j<=100;j++){t=C(M(t,x),1n,BigInt(j));p=A(p,t)}let next=C(M(t,x),1n,101n);if(x[1]>=51n*S)throw Error("tail ratio");let upper=p[1]+2n*next[1];return[fl(S*S,upper),ce(S*S,p[0])]}
let ds=Array.from({length:L-1},(_,j)=>{let d=X.map(r=>r[j+1]-r[j]),d2=d.reduce((a,b)=>a+b*b,0n),e=expneg(d2,2n*B*B),w=C(M(P[j][j+1],e),2n);if(w[0]<=0n)throw Error("edge sign");return{j,d,d2,e,w}});
let AC=X.map(row=>Array.from({length:L},(_,j)=>sum(row.map((x,k)=>C(cov[k][j],x,B)))));let stat=D(D(sum(AC.flatMap((row,i)=>row.map((x,j)=>C(x,X[i][j],B)))),sum(AC.map((row,i)=>row[i]))),C(sum(mu.map(sq)),1n,4n));
let base=D(stat,sum(ds.map(x=>x.w)));
const midpoint=x=>Number(x[0]+x[1])/2/Number(S);
let dFloat=ds.map(x=>({d:x.d.map(t=>Number(t)/1e6),w:midpoint(x.w)}));
let rawFloat=new Float64Array(L*L);for(let {d,w}of dFloat)for(let i=0;i<L;i++)for(let k=0;k<L;k++)rawFloat[i*L+k]+=w*d[i]*d[k];
function op(q){let out=Float64Array.from(q,x=>2*x);for(let {d,w}of dFloat){let v=Array.from({length:L},(_,i)=>{let z=0;for(let j=0;j<L;j++)z+=q[i*L+j]*d[j];return z});let p=v.reduce((s,x,i)=>s+x*d[i],0);for(let i=0;i<L;i++)for(let j=0;j<L;j++)out[i*L+j]+=w*(v[i]*d[j]+v[j]*d[i]-.5*p*d[i]*d[j])}return out}
let dot=(a,b)=>{let z=0;for(let i=0;i<a.length;i++)z+=a[i]*b[i];return z},axpy=(a,b,k)=>Float64Array.from(a,(x,i)=>x+k*b[i]);let Xcg=new Float64Array(L*L),r=rawFloat.slice(),d=r.slice(),cg=[],maxCGRel=0;
for(let i=0;i<12;i++){let rr=dot(r,r),w=op(d),curv=dot(d,w);if(!(curv>0&&Number.isFinite(curv)))throw Error("curvature");let a=rr/curv;Xcg=axpy(Xcg,d,a);r=axpy(r,w,-a);let nr=dot(r,r),b=nr/rr;d=axpy(r,d,b);let row={it:i,rr,curv,a,nr,b};for(let k of ["rr","curv","a","nr","b"]){let er=Math.abs(row[k]-CG[i][k])/Math.abs(CG[i][k]);maxCGRel=Math.max(maxCGRel,er);if(er>1e-9)throw Error("CG "+i+" "+k+" "+er)}cg.push(row)}
function round(q){let max=Math.max(...q.map(Math.abs));return Array.from({length:L},(_,i)=>Array.from({length:L},(_,j)=>Math.round(1e6*(q[i*L+j]+q[j*L+i])/(2*max))))}
let raw=round(rawFloat),pre=round(Xcg),diag=raw.map((row,i)=>row.map((x,j)=>i===j?x:0));
let rawQMatched=0;for(let [k,z]of Object.entries({raw,pre,diag})){if(JSON.stringify(z)!==JSON.stringify(arms[k].Q))throw Error("Q proposal "+k);rawQMatched+=L*L}
const authorScale=10n**36n,small=10n**12n,T=10n**12n,ratio=S/authorScale,rt=a=>a.map(String);
let checkInterval=(a,b,field)=>{if(a[0]<BigInt(b[0])*ratio||a[1]>BigInt(b[1])*ratio)throw Error("containment "+field)};
let results={};for(let [name,arm] of Object.entries(arms)){
let Q=arm.Q.map(row=>row.map(BigInt)),NQ=2n*Q.reduce((s,row)=>s+row.reduce((t,x)=>t+x*x,0n),0n);if(Q.some((row,i)=>row.some((x,j)=>x!==Q[j][i]))||String(NQ)!==arm.summary.normQ)throw Error("norm");
let H00=base,H01=zero,H11=C(A(stat,I(2)),NQ),rows=[];
checkInterval(stat,arm.summary.stat,name+" stat");
for(let edge of ds){let {j,d,d2,e,w}=edge,qd=Q.map(row=>row.reduce((s,x,k)=>s+x*d[k],0n)),p=qd.reduce((s,x,k)=>s+x*d[k],0n),u=qd.reduce((s,x)=>s+x*x,0n),W=NQ*B**4n-4n*u*B*B+p*p,c=N(w),h1=C(c,p,B*B),h2=C(c,W,B**4n),old=arm.rows[j];for(let [k,z] of Object.entries({j,d2,p,u,W}))if(String(z)!==String(old[k]))throw Error("row "+name+" "+j+" "+k);for(let [k,z]of Object.entries({e,c,h0:c,h1,h2}))checkInterval(z,old[k],name+" "+j+" "+k);H01=A(H01,h1);H11=A(H11,h2);rows.push({j,d2:String(d2),p:String(p),u:String(u),W:String(W),e:rt(e),c:rt(c),h1:rt(h1),h2:rt(h2)})}
let H=[H00,H01,H11];H.forEach((x,i)=>checkInterval(x,arm.summary.H[i],name+" H"+i));
let a=midpoint(H00),b=midpoint(H01)/Math.sqrt(Number(NQ)),c=midpoint(H11)/Number(NQ),eigen=(a+c)/2-Math.hypot((a-c)/2,b),p1=BigInt(Math.round(-b/(c-eigen)/Math.sqrt(Number(NQ))*1e18));let q=arm.summary.q.map(BigInt);if(q[0]!==10n**18n||q[1]!==p1)throw Error("Rayleigh proposal "+name+" "+p1+" vs "+q[1]);
let norm=q[0]**2n+q[1]**2n*NQ,num=sum([C(H00,q[0]**2n),C(H01,2n*q[0]*q[1]),C(H11,q[1]**2n*NQ/NQ)]);if(String(norm)!==arm.summary.norm)throw Error("q norm");checkInterval(num,arm.summary.num,name+" num");let E=[fl(num[0]*T,S*norm),ce(num[1]*T,S*norm)],baseTicks=[fl(base[0]*T,S),ce(base[1]*T,S)];if(JSON.stringify(rt(E))!==JSON.stringify(arm.summary.E)||JSON.stringify(rt(baseTicks))!==JSON.stringify(arm.summary.base))throw Error("ticks");
let ld=BigInt(arm.summary.spanLower),x=H00[0]*T-ld*S,y=H11[0]*T-ld*S*NQ,abs=H01[0]**2n>H01[1]**2n?H01[0]**2n:H01[1]**2n,det=x*y-abs*T*T;if(x<=0n||y<=0n||det<=0n)throw Error("PSD");results[name]={NQ:String(NQ),H:H.map(rt),q:rt(q),norm:String(norm),num:rt(num),E:rt(E),base:rt(baseTicks),spanLower:String(ld),PSD:{d0:String(x),d1:String(y),detLower:String(det)},rows}
}
let oldL=-36110134614237n,oldU=-36110134614236n,dmrg=-36159999563000n,newU=BigInt(results.pre.E[1]),gain=oldL-newU,deficit=oldU-dmrg,closing=fl(gain*10n**14n,deficit),ordinaryGain=oldL-BigInt(results.raw.E[1]),diagGain=oldL-BigInt(results.diag.E[1]),preAdv=BigInt(results.raw.E[0])-newU;
return{scale:S.toString(),trace:rt(tr),stat:rt(stat),base:rt(base),checks:{P:L*L,rows:150,QMatched:rawQMatched,cgIterations:cg.length,maxCGRel},cg,results,comparison:{gain:String(gain),deficit:String(deficit),closurePctTicks12:String(closing),ordinaryGain:String(ordinaryGain),diagGain:String(diagGain),preAdv:String(preAdv),primary:4n*gain>=deficit}}
}
const fs=require('fs'); const [p,c,a]=process.argv.slice(2).map(x=>JSON.parse(fs.readFileSync(x,'utf8'))); console.log(JSON.stringify(audit(p,c,a),null,2));
