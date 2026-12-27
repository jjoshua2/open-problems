function proposeBe(mode="full",lim=80,seed=924163){
const n=4,scale=1e6,pairs=[[0,0],[0,1],[0,2],[0,3],[1,1],[1,2],[1,3],[2,2],[2,3],[3,3]],P=[[0,1,2,3],[1,0,2,3],[0,1,3,2],[1,0,3,2]],sg=[1,-1,-1,1];
const un=a=>{let m=Array(16);for(let i=0;i<10;i++){let [k,l]=pairs[i];m[k*4+l]=m[l*4+k]=a[i]}return m},compact=m=>pairs.map(([i,j])=>m[4*i+j]),perm=(a,p)=>{let m=un(a);return pairs.map(([i,j])=>m[4*p[i]+p[j]])};
function invert(m){let L=new Float64Array(16),d=1;for(let i=0;i<4;i++)for(let j=0;j<=i;j++){let z=m[4*i+j];for(let k=0;k<j;k++)z-=L[4*i+k]*L[4*j+k];if(i===j){if(z<=1e-12)return null;L[4*i+j]=Math.sqrt(z);d*=z}else L[4*i+j]=z/L[4*j+j]}let X=new Float64Array(16);for(let j=0;j<4;j++){for(let i=0;i<4;i++){let z=i===j?1:0;for(let k=0;k<i;k++)z-=L[4*i+k]*X[4*k+j];X[4*i+j]=z/L[4*i+i]}for(let i=3;i>=0;i--){let z=X[4*i+j];for(let k=i+1;k<4;k++)z-=L[4*k+i]*X[4*k+j];X[4*i+j]=z/L[4*i+i]}}return{det:d,X}}
function primitive(a,b){let C=a.map((v,i)=>v+b[i]),o=invert(C);if(!o)throw Error("SPD");let X=o.X,tr=0;for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let k=0;k<4;k++)tr+=a[4*i+j]*X[4*j+k]*b[4*k+i];let e=3*tr,k=2/Math.sqrt(Math.PI);for(let i=0;i<4;i++)e-=4*k/Math.sqrt(X[4*i+i]);for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)e+=k/Math.sqrt(X[4*i+i]+X[4*j+j]-2*X[4*i+j]);let G=o.det**(-1.5);return [G,G*e]}
function wedge(a,b){let N=0,H=0;for(let k=0;k<4;k++){let x=primitive(a.raw,b.perms[k]);N+=sg[k]*x[0];H+=sg[k]*x[1]}return [N,H]}
let rng=seed>>>0,rand=()=>{rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return(rng>>>0)/4294967296},pick=a=>a[Math.floor(rand()*a.length)],cand=[],seen=new Set;
function add(a){a=a.map(x=>Math.round(x*scale)/scale);if(mode==="restricted"){for(let j of [1,3,5,8])a[j]=0} // cross indices 01,03,12,23; also index? verify pairs below.
 let raw=un(a);if(!invert(raw))return;let images=P.map(p=>perm(a,p)),key=images.map(x=>x.join(",")).sort()[0];if(seen.has(key))return;let z={a,raw,perms:images.map(un)},[N,H]=wedge(z,z);if(!(N>1e-16&&Number.isFinite(H/N)))return;seen.add(key);z.norm=Math.sqrt(N);z.diag=H/N;cand.push(z)}
let core=[.6,1,1.8,3.1,5.4,9.3,16.2,28,48.6,84,145.8,250,437.4],val=[.018,.03,.045,.075,.135,.225,.405,.675,1.215,2.2];
for(let a of [1.8,5.4,16.2,48.6,145.8])for(let b of [1.8,5.4,16.2,48.6,145.8])for(let d of [.045,.135,.405,1.215])for(let e of [.045,.135,.405,1.215])add([a,0,0,0,d,0,0,b,0,e]);
for(let k=0;k<2600;k++){
 let d=[pick(core),pick(val),pick(core),pick(val)].map(v=>v*Math.exp((rand()-.5)*.8));
 if(k%5===0)d=[Math.exp(-.3+rand()*6.4),Math.exp(-4.5+rand()*5.4),Math.exp(-.3+rand()*6.4),Math.exp(-4.5+rand()*5.4)];
 let a=pairs.map(([i,j],l)=>i===j?d[i]:(rand()-.33)*(.65)*Math.sqrt(d[i]*d[j]));
 // Frequent separable or partially-correlated cases, all same random draws.
 if(k%3===0){a[1]=a[3]=a[5]=a[8]=0}
 if(k%4===0){a[2]=0}
 if(k%5===0){a[6]=0}
 add(a)
}
const N=cand.length,diag=cand.map(x=>x.diag),norms=cand.map(x=>x.norm),sel=[diag.indexOf(Math.min(...diag))],used=new Set(sel),Ss=[],Hs=[],Ps=[],rem=new Float64Array(N).fill(1);
function addcol(j){let s=new Float64Array(N),h=new Float64Array(N),p=new Float64Array(N),k=Ss.length;for(let i=0;i<N;i++){let v=wedge(cand[i],cand[j]),z=norms[i]*norms[j];s[i]=v[0]/z;h[i]=v[1]/z}let l=Ps.map(x=>x[j]),d=Math.sqrt(Math.max(0,rem[j]));if(d<1e-5)throw Error("dependent");l.push(d);for(let i=0;i<N;i++){let z=s[i];for(let t=0;t<k;t++)z-=l[t]*Ps[t][i];p[i]=z/d;rem[i]-=p[i]*p[i]}Ss.push(s);Hs.push(h);Ps.push(p)}
function solve(N,H){let n=N.length,L=Array.from({length:n},()=>new Float64Array(n));for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let z=N[i][j];for(let k=0;k<j;k++)z-=L[i][k]*L[j][k];if(i===j){if(z<1e-9)return null;L[i][j]=Math.sqrt(z)}else L[i][j]=z/L[j][j]}
let Y=Array.from({length:n},()=>new Float64Array(n));for(let j=0;j<n;j++)for(let i=0;i<n;i++){let z=H[i][j];for(let k=0;k<i;k++)z-=L[i][k]*Y[k][j];Y[i][j]=z/L[i][i]}let M=Array.from({length:n},()=>new Float64Array(n));for(let i=0;i<n;i++)for(let j=0;j<n;j++){let z=Y[i][j];for(let k=0;k<j;k++)z-=L[j][k]*M[i][k];M[i][j]=z/L[j][j]}
let V=Array.from({length:n},(_,i)=>Float64Array.from({length:n},(_,j)=>+(i===j)));for(let sweep=0;sweep<25;sweep++){let mx=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let x=M[i][j];mx=Math.max(mx,Math.abs(x));if(Math.abs(x)<1e-12)continue;let t=(M[j][j]-M[i][i])/(2*x),r=Math.sign(t||1)/(Math.abs(t)+Math.sqrt(1+t*t)),c=1/Math.sqrt(1+r*r),s=r*c;let d1=M[i][i],d2=M[j][j];M[i][i]=d1-r*x;M[j][j]=d2+r*x;M[i][j]=M[j][i]=0;for(let k=0;k<n;k++){if(k!==i&&k!==j){let u=M[k][i],v=M[k][j];M[k][i]=M[i][k]=c*u-s*v;M[k][j]=M[j][k]=s*u+c*v}let u=V[k][i],v=V[k][j];V[k][i]=c*u-s*v;V[k][j]=s*u+c*v}}if(mx<1e-10)break}
let id=0;for(let i=1;i<n;i++)if(M[i][i]<M[id][id])id=i;let q=new Float64Array(n);for(let i=n-1;i>=0;i--){let z=V[i][id];for(let j=i+1;j<n;j++)z-=L[j][i]*q[j];q[i]=z/L[i][i]}return{E:M[id][id],q:Array.from(q)}}
addcol(sel[0]);let out=[];
for(let k=1;k<=lim;k++){let NN=sel.map((i)=>sel.map((j,b)=>Ss[b][i])),HH=sel.map((i)=>sel.map((j,b)=>Hs[b][i])),r=solve(NN,HH);if(!r)break;let coeff=r.q.map((v,i)=>v/norms[sel[i]]);if(k===1||k%10===0||k===lim){let x={label:mode+k,basis:sel.map(i=>cand[i].a.map(v=>String(Math.round(v*1e6)))),q:coeff.map(v=>String(BigInt(Math.round(v*1e12)))),scale:1000000,proposalE:r.E,candidates:N};out.push(x);if(typeof notify==="function")notify({mode,k,E:r.E,candidates:N})}if(k===lim)break;
let mx=0,next=-1;for(let i=0;i<N;i++){if(used.has(i)||rem[i]<1e-7||!Number.isFinite(rem[i]))continue;let res=0;for(let j=0;j<k;j++)res+=(Hs[j][i]-r.E*Ss[j][i])*r.q[j];let gain=res*res/rem[i]/Math.max(1,diag[i]-r.E);if(gain>mx){mx=gain;next=i}}if(next<0)break;sel.push(next);used.add(next);addcol(next)}
return out;
}
if(typeof require!=="undefined")console.log(JSON.stringify(proposeBe(process.argv[2]||'full',Number(process.argv[3]||80),924163),null,2));
