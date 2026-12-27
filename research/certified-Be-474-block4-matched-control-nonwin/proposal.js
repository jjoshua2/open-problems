
const ps=[[0,0],[0,1],[0,2],[0,3],[1,1],[1,2],[1,3],[2,2],[2,3],[3,3]],P=[[0,1,2,3],[1,0,2,3],[0,1,3,2],[1,0,3,2]],sg=[1,-1,-1,1],di=[0,4,7,9],off=[[0,1,1],[0,2,2],[0,3,3],[1,2,5],[1,3,6],[2,3,8]];
function full(a){let m=Array(16);for(let i=0;i<10;i++){let [u,v]=ps[i];m[4*u+v]=m[4*v+u]=a[i]}return m}
function perm(a,p){let m=full(a);return ps.map(([i,j])=>m[4*p[i]+p[j]])}
function canonical(a){return P.map(p=>perm(a,p).join(',')).sort()[0]}
function d3(a,b,c,d,e,f,g,h,i){return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)}
function inv(S){let [a,b,c,d,e,f,g,h,i,j]=S,
J0=d3(e,f,g,f,h,i,g,i,j),J1=-d3(b,c,d,f,h,i,g,i,j),J2=d3(b,c,d,e,f,g,g,i,j),J3=-d3(b,c,d,e,f,g,f,h,i),
J4=d3(a,c,d,c,h,i,d,i,j),J5=-d3(a,c,d,b,f,g,d,i,j),J6=d3(a,c,d,b,f,g,c,h,i),
J7=d3(a,b,d,b,e,g,d,g,j),J8=-d3(a,b,d,b,e,g,c,f,i),J9=d3(a,b,c,b,e,f,c,f,h),
det=a*J0+b*J1+c*J2+d*J3;
if(!(a>0&&a*e-b*b>0&&J9>0&&det>0))return null;
return {det,G:[J0/det,J1/det,J2/det,J3/det,J4/det,J5/det,J6/det,J7/det,J8/det,J9/det]}}
const cache=new WeakMap;
function prep(a){let z=cache.get(a);if(z)return z;let m=full(a),sq=ps.map(([i,j])=>{let v=0;for(let k=0;k<4;k++)v+=m[4*i+k]*m[4*k+j];return v});z={a,perms:P.map(p=>perm(a,p)),sq,tr:a[0]+a[4]+a[7]+a[9]};cache.set(a,z);return z}
function prim(a,b){let S=a.a.map((v,i)=>v+b[i]),r=inv(S);if(!r)throw Error('nonSPD primitive');let G=r.G,tr=a.tr;for(let k=0;k<10;k++)tr-=a.sq[k]*G[k]*(ps[k][0]===ps[k][1]?1:2);let E=3*tr,C=2/Math.sqrt(Math.PI);for(let i of di)E-=4*C/Math.sqrt(G[i]);for(let [i,j,k]of off)E+=C/Math.sqrt(G[di[i]]+G[di[j]]-2*G[k]);let N=r.det**(-1.5);return [N,N*E]}
function wedge(a,b){a=prep(a);b=prep(b);let N=0,H=0;for(let k=0;k<4;k++){let x=prim(a,b.perms[k]);N+=sg[k]*x[0];H+=sg[k]*x[1]}return [N,H]}
function solveBasis(N,H){let n=N.length,L=Array.from({length:n},()=>new Float64Array(n));for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let z=N[i][j];for(let k=0;k<j;k++)z-=L[i][k]*L[j][k];if(i===j){if(z<1e-9)return null;L[i][j]=Math.sqrt(z)}else L[i][j]=z/L[j][j]}
let Y=Array.from({length:n},()=>new Float64Array(n));for(let j=0;j<n;j++)for(let i=0;i<n;i++){let z=H[i][j];for(let k=0;k<i;k++)z-=L[i][k]*Y[k][j];Y[i][j]=z/L[i][i]}let M=Array.from({length:n},()=>new Float64Array(n));for(let i=0;i<n;i++)for(let j=0;j<n;j++){let z=Y[i][j];for(let k=0;k<j;k++)z-=L[j][k]*M[i][k];M[i][j]=z/L[j][j]}
// Jacobi diagonalization
let V=Array.from({length:n},(_,i)=>Float64Array.from({length:n},(_,j)=>i===j?1:0));for(let sweep=0;sweep<25;sweep++){let mx=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let x=M[i][j];mx=Math.max(mx,Math.abs(x));if(Math.abs(x)<1e-12)continue;let t=(M[j][j]-M[i][i])/(2*x),r=Math.sign(t||1)/(Math.abs(t)+Math.sqrt(1+t*t)),c=1/Math.sqrt(1+r*r),s=r*c;let d1=M[i][i],d2=M[j][j];M[i][i]=d1-r*x;M[j][j]=d2+r*x;M[i][j]=M[j][i]=0;for(let k=0;k<n;k++){if(k!==i&&k!==j){let u=M[k][i],v=M[k][j];M[k][i]=M[i][k]=c*u-s*v;M[k][j]=M[j][k]=s*u+c*v}let u=V[k][i],v=V[k][j];V[k][i]=c*u-s*v;V[k][j]=s*u+c*v}}if(mx<1e-10)break}
let id=0;for(let i=1;i<n;i++)if(M[i][i]<M[id][id])id=i;let q=new Float64Array(n);for(let i=n-1;i>=0;i--){let z=V[i][id];for(let j=i+1;j<n;j++)z-=L[j][i]*q[j];q[i]=z/L[i][i]}return {E:M[id][id],q:Array.from(q),L}}


async function extend(input,lim=474,seed=647203,mode="block",checkpoint=async()=>{},resume=null){
const startTime=Date.now();let evals=0,gradEvals=0,rankingMs=0,fullSolves=0,blockSteps=0,rotationFallbacks=0;let rng=seed>>>0,rand=()=>{rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return(rng>>>0)/4294967296},pick=a=>a[Math.floor(rand()*a.length)],round=x=>Math.round(x*1e6)/1e6;
let basis0=input.basis.map(a=>a.map(x=>Number(x)/1e6)),cand=basis0.slice(),seen=new Set(cand.map(canonical)),tags=Array(basis0.length).fill('seed');
function add(A,tag){A=A.map(round);let key=canonical(A);if(!inv(A)||seen.has(key))return;let z=(evals++,wedge(A,A))[0];if(!(z>1e-24&&Number.isFinite(z)))return;seen.add(key);cand.push(A);tags.push(tag)}
const co=[.025,.075,.2,.6,2,6,20,60],nuc=[.025,.1,.4,1.5,5,15,50,150,500,1500,5000],joint=[.05,.2,.8,3,12,48,192],opp=off.filter(([i,j])=>i<2&&j>=2);
let sourceIds=Array.from({length:60},(_,i)=>basis0.length-60+i),amp=Array.from({length:basis0.length-60},(_,i)=>({i,v:Math.abs(Number(input.q[i]))*Math.sqrt((evals++,wedge(basis0[i],basis0[i]))[0])}));amp.sort((a,b)=>b.v-a.v||a.i-b.i);sourceIds.push(...amp.slice(0,20).map(a=>a.i));
function mutation(){let a=pick(basis0),b=a.slice(),s=[Math.exp((rand()-.5)*1.3),Math.exp((rand()-.5)*1.7),Math.exp((rand()-.5)*1.3),Math.exp((rand()-.5)*1.7)];for(let i=0;i<4;i++)b[di[i]]*=s[i];for(let [i,j,p]of off)b[p]=a[p]*Math.sqrt(s[i]*s[j])+(rand()-.5)*.28*Math.sqrt(b[di[i]]*b[di[j]]);return b}
for(let a of sourceIds.map(i=>basis0[i])){for(let [i,j,k]of off)for(let z of co){let b=a.slice();b[di[i]]+=z;b[di[j]]+=z;b[k]-=z;add(b,"pair")}for(let i=0;i<4;i++)for(let z of nuc){let b=a.slice();b[di[i]]+=z;add(b,"nuclear")}}
for(let k=0;k<1000;k++)add(mutation(),"common-mutation");
let commonN=cand.length,jointN=0;let N=cand.length,norms=[],diag=[];for(let a of cand){let [s,h]=(evals++,wedge(a,a));norms.push(Math.sqrt(s));diag.push(h/s)}
let sel=resume?resume.last.sel.slice():Array.from({length:basis0.length},(_,i)=>i),used=new Set(sel),Ss=[],Hs=[],Ps=[],rem=new Float64Array(N).fill(1),L=[],coef=[],HO=[];
let dot=(a,b)=>{let s=0;for(let i=0;i<a.length;i++)s+=a[i]*b[i];return s},norm=a=>Math.sqrt(dot(a,a));
function addcol(j){let s=new Float64Array(N),h=new Float64Array(N),p=new Float64Array(N),k=Ss.length;for(let i=0;i<N;i++){let v=(evals++,wedge(cand[i],cand[j])),z=norms[i]*norms[j];s[i]=v[0]/z;h[i]=v[1]/z}
let l=Ps.map(x=>x[j]),d=Math.sqrt(Math.max(0,rem[j]));if(d<1e-5)throw Error('dependent '+j);l.push(d);L.push(l);
for(let i=0;i<N;i++){let z=s[i];for(let t=0;t<k;t++)z-=l[t]*Ps[t][i];p[i]=z/d;rem[i]-=p[i]*p[i]}
let c=new Float64Array(k+1);c[k]=1/d;for(let i=0;i<k;i++)for(let t=0;t<coef[i].length;t++)c[t]-=l[i]*coef[i][t]/d;
let hq=new Float64Array(k);for(let i=0;i<k;i++){let z=0;for(let t=0;t<coef[i].length;t++)z+=coef[i][t]*h[sel[t]];hq[i]=z}
let row=new Float64Array(k+1),dval=h[j];for(let i=0;i<k;i++){let z=0;for(let t=0;t<k;t++)z+=HO[i][t]*l[t];row[i]=(hq[i]-z)/d;dval+=l[i]*(z-2*hq[i])}
row[k]=dval/d**2;for(let i=0;i<k;i++)HO[i].push(row[i]);HO.push(Array.from(row));coef.push(c);Ss.push(s);Hs.push(h);Ps.push(p)
}
sel.forEach(addcol);
function mv(x){return Float64Array.from(HO,r=>dot(r,x))}
function davidson(start){let n=HO.length,x=Float64Array.from({length:n},(_,i)=>start[i]||0),z=norm(x);for(let i=0;i<n;i++)x[i]/=z;let E=0,res=0;
 for(let cycle=0;cycle<4;cycle++){
 let V=[x],HV=[mv(x)];for(let iter=0;iter<18;iter++){
 let m=V.length,B=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>.5*(dot(V[i],HV[j])+dot(V[j],HV[i])))),r=solveBasis(Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>+(i===j))),B);
 x=new Float64Array(n);let y=new Float64Array(n);for(let j=0;j<m;j++)for(let i=0;i<n;i++){x[i]+=r.q[j]*V[j][i];y[i]+=r.q[j]*HV[j][i]}
 E=dot(x,y);let rr=Float64Array.from(y,(v,i)=>v-E*x[i]);res=norm(rr);if(res<1e-7)return {x,E,res};
 let t=Float64Array.from(rr,(v,i)=>-v/Math.max(.05,HO[i][i]-E));for(let rep=0;rep<2;rep++)for(let v of V){let z=dot(t,v);for(let i=0;i<n;i++)t[i]-=z*v[i]}
 let z=norm(t);if(z<1e-14){break}for(let i=0;i<n;i++)t[i]/=z;V.push(t);HV.push(mv(t));
 }}
 return {x,E,res}
}
let qraw0=resume?resume.last.q.map((x,i)=>Number(x)*norms[sel[i]]):input.q.map((x,i)=>Number(x)*norms[i]),x=Float64Array.from({length:sel.length},(_,j)=>{let z=0;for(let i=j;i<sel.length;i++)z+=L[i][j]*qraw0[i];return z}),z=norm(x);for(let i=0;i<x.length;i++)x[i]/=z;
let out=resume?resume.out.filter(r=>r.k<resume.last.k):[];
for(let k=sel.length;k<=lim;k++){
 let r;if(mode==="conv"||(k-basis0.length)%4===0||k===lim||k===sel.length&&x.length!==k){r=davidson(x);fullSolves++;x=r.x}else{let y=mv(x),E=dot(x,y);r={x,E,res:norm(Float64Array.from(y,(v,i)=>v-E*x[i]))}}let qraw=new Float64Array(k);for(let i=0;i<k;i++)for(let j=0;j<coef[i].length;j++)qraw[j]+=coef[i][j]*x[i];let q=qraw.map((q,i)=>q/norms[sel[i]]),row={k,E:r.E,res:r.res,sel:sel.slice(),q:Array.from(q)};out.push(row);if((k-354)%20===0||k===lim)await checkpoint({cand:sel.map(i=>cand[i]),tags:sel.map(i=>tags[i]),out:out.filter(x=>[354,374,394,414,434,454,474].includes(x.k)),last:row,N,sourceIds,commonN,jointN,poolTags:tags.reduce((a,v)=>(a[v]=(a[v]||0)+1,a),{}),evals,gradEvals,rankingMs,fullSolves,blockSteps,rotationFallbacks,wallMs:Date.now()-startTime});
 if(k%10===0||k===lim)notify({k,E:r.E,res:r.res,N,tag:tags[sel.at(-1)]});if(k>=lim)break;
 let stamp=Date.now(),mx=0,next=-1;for(let i=0;i<N;i++){if(used.has(i)||rem[i]<1e-7||!Number.isFinite(rem[i]))continue;let res=0;for(let j=0;j<k;j++)res+=(Hs[j][i]-r.E*Ss[j][i])*qraw[j];gradEvals++;let gain=res*res/rem[i]/Math.max(1,diag[i]-r.E);if(gain>mx){mx=gain;next=i}}
 rankingMs+=Date.now()-stamp;if(next<0)break;sel.push(next);used.add(next);addcol(next);if(mode==="block"){let g=0;for(let i=0;i<k;i++)g+=HO[k][i]*x[i];let h=HO[k][k]-r.E,t=-2*g/(h+Math.hypot(h,2*g));if(!Number.isFinite(t)||Math.abs(t)>10){t=0;rotationFallbacks++}let den=Math.hypot(1,t);x=Float64Array.from({length:k+1},(_,i)=>i===k?t/den:x[i]/den);blockSteps++;}
}
let last=out.at(-1);return {cand:last.sel.map(i=>cand[i]),tags:last.sel.map(i=>tags[i]),out,last,N,sourceIds,commonN,jointN,poolTags:tags.reduce((a,v)=>(a[v]=(a[v]||0)+1,a),{}),evals,gradEvals,rankingMs,wallMs:Date.now()-startTime}
}

if(typeof require!=="undefined"){const fs=require("fs"),seed=JSON.parse(fs.readFileSync(process.argv[2],"utf8")).find(x=>x.label==="ablation354"),mode=process.argv[3]||"block",resume=process.argv[4]?JSON.parse(fs.readFileSync(process.argv[4],"utf8")):null;extend(seed,474,647203,mode,async()=>{},resume).then(z=>console.log(JSON.stringify(z)))}