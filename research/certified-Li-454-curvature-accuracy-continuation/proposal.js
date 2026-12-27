const notify=x=>console.error(JSON.stringify(x));
const swap=[1,0,2];
function inv(S){let [a,b,c,d,e,f]=S,det=a*(d*f-e*e)-b*(b*f-c*e)+c*(b*e-c*d);if(!(det>0))throw Error('SPD');return {det,G:[(d*f-e*e)/det,(c*e-b*f)/det,(b*e-c*d)/det,(a*f-c*c)/det,(b*c-a*e)/det,(a*d-b*b)/det]}}
const full=A=>[[A[0],A[1],A[2]],[A[1],A[3],A[4]],[A[2],A[4],A[5]]],sw=A=>[A[3],A[1],A[4],A[0],A[2],A[5]];
function prim(A,B){let S=A.map((v,i)=>v+B[i]),{det,G}=inv(S),F=full(A),H=full(B),I=full(G),tr=0;for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++)tr+=F[i][j]*I[j][k]*H[k][i];let E=3*tr,C=2/Math.sqrt(Math.PI);for(let i=0;i<3;i++)E-=3*C/Math.sqrt(I[i][i]);for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)E+=C/Math.sqrt(I[i][i]+I[j][j]-2*I[i][j]);let N=det**(-1.5);return [N,N*E]}
function wedge(A,B){let x=prim(A,B),y=prim(A,sw(B));return [x[0]-y[0],x[1]-y[1]]}

function prep(A){let [a,b,c,d,e,f]=A;return{A,tr:a+d+f,Q:[a*a+b*b+c*c,b*(a+d)+c*e,c*(a+f)+b*e,b*b+d*d+e*e,b*c+e*(d+f),c*c+e*e+f*f]}}
function pfast(A,B){let [a,b,c,d,e,f]=A.A;let g=B.A;a+=g[0];b+=g[1];c+=g[2];d+=g[3];e+=g[4];f+=g[5];let i=d*f-e*e,j=c*e-b*f,k=b*e-c*d,l=a*f-c*c,m=b*c-a*e,n=a*d-b*b,det=a*i+b*j+c*k;let Q=B.Q,kin=3*(B.tr-(Q[0]*i+2*Q[1]*j+2*Q[2]*k+Q[3]*l+2*Q[4]*m+Q[5]*n)/det),v=2*Math.sqrt(det/Math.PI),E=kin+v*(1/Math.sqrt(i+l-2*j)+1/Math.sqrt(i+n-2*k)+1/Math.sqrt(l+n-2*m)-3*(1/Math.sqrt(i)+1/Math.sqrt(l)+1/Math.sqrt(n))),N=det**(-1.5);return[N,N*E]}
const wm=new WeakMap;function getp(a){let p=wm.get(a);if(!p){p=[prep(a),prep(sw(a))];wm.set(a,p)}return p}
function wedgeFast(a,b){let A=getp(a)[0],B=getp(b),x=pfast(A,B[0]),y=pfast(A,B[1]);return[x[0]-y[0],x[1]-y[1]]}
function solveBasis(N,H){let n=N.length,L=Array.from({length:n},()=>new Float64Array(n));for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let z=N[i][j];for(let k=0;k<j;k++)z-=L[i][k]*L[j][k];if(i===j){if(z<1e-9)return null;L[i][j]=Math.sqrt(z)}else L[i][j]=z/L[j][j]}
let Y=Array.from({length:n},()=>new Float64Array(n));for(let j=0;j<n;j++)for(let i=0;i<n;i++){let z=H[i][j];for(let k=0;k<i;k++)z-=L[i][k]*Y[k][j];Y[i][j]=z/L[i][i]}let M=Array.from({length:n},()=>new Float64Array(n));for(let i=0;i<n;i++)for(let j=0;j<n;j++){let z=Y[i][j];for(let k=0;k<j;k++)z-=L[j][k]*M[i][k];M[i][j]=z/L[j][j]}
// Jacobi diagonalization
let V=Array.from({length:n},(_,i)=>Float64Array.from({length:n},(_,j)=>i===j?1:0));for(let sweep=0;sweep<25;sweep++){let mx=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let x=M[i][j];mx=Math.max(mx,Math.abs(x));if(Math.abs(x)<1e-12)continue;let t=(M[j][j]-M[i][i])/(2*x),r=Math.sign(t||1)/(Math.abs(t)+Math.sqrt(1+t*t)),c=1/Math.sqrt(1+r*r),s=r*c;let d1=M[i][i],d2=M[j][j];M[i][i]=d1-r*x;M[j][j]=d2+r*x;M[i][j]=M[j][i]=0;for(let k=0;k<n;k++){if(k!==i&&k!==j){let u=M[k][i],v=M[k][j];M[k][i]=M[i][k]=c*u-s*v;M[k][j]=M[j][k]=s*u+c*v}let u=V[k][i],v=V[k][j];V[k][i]=c*u-s*v;V[k][j]=s*u+c*v}}if(mx<1e-10)break}
let id=0;for(let i=1;i<n;i++)if(M[i][i]<M[id][id])id=i;let q=new Float64Array(n);for(let i=n-1;i>=0;i--){let z=V[i][id];for(let j=i+1;j<n;j++)z-=L[j][i]*q[j];q[i]=z/L[i][i]}return {E:M[id][id],q:Array.from(q),L}}


async function extend(input,lim=454,seed=193753,mode="baseline",checkpoint=async()=>{}){
const startTime=Date.now();let evals=0,gradEvals=0,curvatureEvals=0,fallbacks=0,rankingMs=0,decision=[];let rng=seed>>>0,rand=()=>{rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return(rng>>>0)/4294967296},pick=a=>a[Math.floor(rand()*a.length)],round=x=>Math.round(x*1e6)/1e6;
let basis0=input.basis.map(a=>a.map(x=>Number(x)/1e6)),cand=basis0.slice(),canon=a=>[a.join(','),sw(a).join(',')].sort()[0],seen=new Set(cand.map(canon)),tags=Array(basis0.length).fill('seed');
function add(A,tag){A=A.map(round);let [a,b,c,d,e,f]=A;let det=a*(d*f-e*e)-b*(b*f-c*e)+c*(b*e-c*d);if(!(a>0&&a*d-b*b>0&&det>0)||seen.has(canon(A)))return;let z=(evals++,wedgeFast(A,A))[0];if(!(z>1e-24&&Number.isFinite(z)))return;seen.add(canon(A));cand.push(A);tags.push(tag)}
const di=[0,3,5],off=[[0,1,1],[0,2,2],[1,2,4]],co=[.015,.05,.15,.45,1.35,4,12,36,108],nuc=[.03,.1,.3,1,3,10,30,100,300,1000,3000,10000];
let sourceIds=Array.from({length:90},(_,i)=>basis0.length-90+i),amp=Array.from({length:basis0.length-90},(_,i)=>({i,v:Math.abs(Number(input.q[i]))*Math.sqrt((evals++,wedgeFast(basis0[i],basis0[i]))[0])}));amp.sort((a,b)=>b.v-a.v||a.i-b.i);sourceIds.push(...amp.slice(0,30).map(a=>a.i));for(let a of sourceIds.map(i=>basis0[i])){
 for(let [i,j,k]of off)for(let z of co){let b=a.slice();b[di[i]]+=z;b[di[j]]+=z;b[k]-=z;add(b,"pair");}
 for(let i=0;i<3;i++)for(let z of nuc){let b=a.slice();b[di[i]]+=z;add(b,"nuclear");}
}
for(let k=0;k<1200;k++){let a=pick(basis0),b=a.slice(),s=[Math.exp((rand()-.5)*1.3),Math.exp((rand()-.5)*1.7),Math.exp((rand()-.5)*1.3)];for(let i=0;i<3;i++)b[di[i]]*=s[i];for(let [i,j,p]of off)b[p]=a[p]*Math.sqrt(s[i]*s[j])+(rand()-.5)*.28*Math.sqrt(b[di[i]]*b[di[j]]);add(b,"mutation")}
let N=cand.length,norms=[],diag=[];for(let a of cand){let [s,h]=(evals++,wedgeFast(a,a));norms.push(Math.sqrt(s));diag.push(h/s)}
let sel=Array.from({length:basis0.length},(_,i)=>i),used=new Set(sel),Ss=[],Hs=[],Ps=[],rem=new Float64Array(N).fill(1),L=[],coef=[],HO=[];
let dot=(a,b)=>{let s=0;for(let i=0;i<a.length;i++)s+=a[i]*b[i];return s},norm=a=>Math.sqrt(dot(a,a));
function addcol(j){let s=new Float64Array(N),h=new Float64Array(N),p=new Float64Array(N),k=Ss.length;for(let i=0;i<N;i++){let v=(evals++,wedgeFast(cand[i],cand[j])),z=norms[i]*norms[j];s[i]=v[0]/z;h[i]=v[1]/z}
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
let qraw0=input.q.map((x,i)=>Number(x)*norms[i]),x=Float64Array.from({length:sel.length},(_,j)=>{let z=0;for(let i=j;i<sel.length;i++)z+=L[i][j]*qraw0[i];return z}),z=norm(x);for(let i=0;i<x.length;i++)x[i]/=z;
let out=[];
for(let k=sel.length;k<=lim;k++){
 let r=davidson(x);x=r.x;let qraw=new Float64Array(k);for(let i=0;i<k;i++)for(let j=0;j<coef[i].length;j++)qraw[j]+=coef[i][j]*x[i];let q=qraw.map((q,i)=>q/norms[sel[i]]),row={k,E:r.E,res:r.res,sel:sel.slice(),q:Array.from(q)};out.push(row);if([394,424,454].includes(k)||k===lim)await checkpoint({cand:sel.map(i=>cand[i]),tags:sel.map(i=>tags[i]),out:out.filter(x=>[374,394,424,454,k].includes(x.k)),last:row,N,poolTags:tags.reduce((a,v)=>(a[v]=(a[v]||0)+1,a),{}),sourceIds,evals,gradEvals,curvatureEvals,fallbacks,rankingMs,wallMs:Date.now()-startTime,decision});
 if(k%10===0||k===lim)notify({k,E:r.E,res:r.res,N,tag:tags[sel.at(-1)]});if(k>=lim)break;
 let stamp=Date.now(),mx=0,next=-1,short=[];for(let i=0;i<N;i++){if(used.has(i)||rem[i]<3e-7||!Number.isFinite(rem[i]))continue;let res=0;for(let j=0;j<k;j++)res+=(Hs[j][i]-r.E*Ss[j][i])*qraw[j];gradEvals++;let gain=res*res/rem[i]/Math.max(1,diag[i]-r.E);if(gain>mx){mx=gain;next=i}if(mode==="curvature")short.push({i,res,gain})}
 let baseNext=next,chosenInfo=null;
 if(mode==="curvature"){short.sort((a,b)=>b.gain-a.gain||a.i-b.i);short=short.slice(0,64);let rp=mv(x);for(let j=0;j<k;j++)rp[j]-=r.E*x[j];let best=-Infinity;
 for(let cand0 of short){let i=cand0.i,alpha=Ps.map(p=>p[i]),c=new Float64Array(k);for(let j=0;j<k;j++)for(let l=0;l<coef[j].length;l++)c[l]+=alpha[j]*coef[j][l];let hproj=0,ha=0,asq=dot(alpha,alpha);for(let j=0;j<k;j++){hproj+=c[j]*Hs[j][i];ha+=alpha[j]*dot(HO[j],alpha)}let h=(diag[i]-r.E-2*hproj+ha+r.E*asq)/rem[i],res=(cand0.res-dot(alpha,rp))/Math.sqrt(rem[i]),score;
 curvatureEvals++;if(!Number.isFinite(h)||!Number.isFinite(res)||h<.001){score=cand0.gain;fallbacks++}else score=2*res*res/(Math.hypot(h,2*res)+h);
 if(score>best){best=score;next=i;chosenInfo={h,res,score,baseScore:cand0.gain}}}
 }
 rankingMs+=Date.now()-stamp;decision.push({rank:k+1,baseNext,next,baseScore:mx,chosenInfo,chosenTag:tags[next]});
 if(next<0)break;sel.push(next);used.add(next);addcol(next)
}
let last=out.at(-1);return {cand:last.sel.map(i=>cand[i]),tags:last.sel.map(i=>tags[i]),out,last,N,sourceIds,poolTags:tags.reduce((a,v)=>(a[v]=(a[v]||0)+1,a),{}),evals,gradEvals,curvatureEvals,fallbacks,rankingMs,wallMs:Date.now()-startTime,decision}
}



const fs=require("fs"),seed=JSON.parse(fs.readFileSync(process.argv[2],"utf8")).find(x=>x.label==="curv374"),mode=process.argv[3];if(!["baseline","curvature"].includes(mode))throw Error("mode");(async()=>{let z=await extend(seed,454,193753,mode);console.log(JSON.stringify({...z,out:z.out.filter(x=>[374,394,424,454].includes(x.k))}))})()
