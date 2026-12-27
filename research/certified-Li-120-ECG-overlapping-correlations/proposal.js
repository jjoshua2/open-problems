const MODE=process.argv[3]||'correlated'; const notify=x=>console.error(JSON.stringify(x));
const swap=[1,0,2];
function inv(S){let [a,b,c,d,e,f]=S,det=a*(d*f-e*e)-b*(b*f-c*e)+c*(b*e-c*d);if(!(det>0))throw Error('SPD');return {det,G:[(d*f-e*e)/det,(c*e-b*f)/det,(b*e-c*d)/det,(a*f-c*c)/det,(b*c-a*e)/det,(a*d-b*b)/det]}}
const full=A=>[[A[0],A[1],A[2]],[A[1],A[3],A[4]],[A[2],A[4],A[5]]],sw=A=>[A[3],A[1],A[4],A[0],A[2],A[5]];
function prim(A,B){let S=A.map((v,i)=>v+B[i]),{det,G}=inv(S),F=full(A),H=full(B),I=full(G),tr=0;for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++)tr+=F[i][j]*I[j][k]*H[k][i];let E=3*tr,C=2/Math.sqrt(Math.PI);for(let i=0;i<3;i++)E-=3*C/Math.sqrt(I[i][i]);for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)E+=C/Math.sqrt(I[i][i]+I[j][j]-2*I[i][j]);let N=det**(-1.5);return [N,N*E]}
function wedge(A,B){let x=prim(A,B),y=prim(A,sw(B));return [x[0]-y[0],x[1]-y[1]]}
function solveBasis(N,H){let n=N.length,L=Array.from({length:n},()=>new Float64Array(n));for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let z=N[i][j];for(let k=0;k<j;k++)z-=L[i][k]*L[j][k];if(i===j){if(z<1e-9)return null;L[i][j]=Math.sqrt(z)}else L[i][j]=z/L[j][j]}
let Y=Array.from({length:n},()=>new Float64Array(n));for(let j=0;j<n;j++)for(let i=0;i<n;i++){let z=H[i][j];for(let k=0;k<i;k++)z-=L[i][k]*Y[k][j];Y[i][j]=z/L[i][i]}let M=Array.from({length:n},()=>new Float64Array(n));for(let i=0;i<n;i++)for(let j=0;j<n;j++){let z=Y[i][j];for(let k=0;k<j;k++)z-=L[j][k]*M[i][k];M[i][j]=z/L[j][j]}
// Jacobi diagonalization
let V=Array.from({length:n},(_,i)=>Float64Array.from({length:n},(_,j)=>i===j?1:0));for(let sweep=0;sweep<25;sweep++){let mx=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let x=M[i][j];mx=Math.max(mx,Math.abs(x));if(Math.abs(x)<1e-12)continue;let t=(M[j][j]-M[i][i])/(2*x),r=Math.sign(t||1)/(Math.abs(t)+Math.sqrt(1+t*t)),c=1/Math.sqrt(1+r*r),s=r*c;let d1=M[i][i],d2=M[j][j];M[i][i]=d1-r*x;M[j][j]=d2+r*x;M[i][j]=M[j][i]=0;for(let k=0;k<n;k++){if(k!==i&&k!==j){let u=M[k][i],v=M[k][j];M[k][i]=M[i][k]=c*u-s*v;M[k][j]=M[j][k]=s*u+c*v}let u=V[k][i],v=V[k][j];V[k][i]=c*u-s*v;V[k][j]=s*u+c*v}}if(mx<1e-10)break}
let id=0;for(let i=1;i<n;i++)if(M[i][i]<M[id][id])id=i;let q=new Float64Array(n);for(let i=n-1;i>=0;i--){let z=V[i][id];for(let j=i+1;j<n;j++)z-=L[j][i]*q[j];q[i]=z/L[i][i]}return {E:M[id][id],q:Array.from(q),L}}

function improved(initial,lim=65,seed=12345678){
let rng=seed>>>0,rand=()=>{rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return(rng>>>0)/4294967296},pick=a=>a[Math.floor(rand()*a.length)],round=x=>Math.round(x*1e6)/1e6;
let cand=initial.map(a=>a.map(x=>Number(x)/1e6)),seen=new Set(cand.map(a=>a.join(',')));
function add(A){A=A.map(round);let [a,b,c,d,e,f]=A;let det=a*(d*f-e*e)-b*(b*f-c*e)+c*(b*e-c*d);if(!(a>0&&a*d-b*b>0&&det>0)||seen.has(A.join(',')))return;seen.add(A.join(','));cand.push(A)}
let core=[.22,.6,1,1.8,3.1,5.4,9.3,16.2,28,48.6,84,145.8,250,437.4],val=[.018,.03,.045,.075,.135,.225,.405,.675,1.215,2.2];
for(let a of core.filter((_,i)=>i%2===1))for(let f of core.filter((_,i)=>i%2===1))for(let d of val)for(let c of [0,.1,.25]){let x=c*Math.min(a,f);add([a-x,0,x,d,0,f-x])}
for(let k=0;k<6500;k++){
let a=pick(core)*Math.exp((rand()-.5)*.9),f=pick(core)*Math.exp((rand()-.5)*.9),d=pick(val)*Math.exp((rand()-.5)*.9);
if(k%3===0){a=Math.exp(-1+rand()*6.9);f=Math.exp(-1+rand()*6.9);d=Math.exp(-4.5+rand()*5.5)}
let b=(rand()-.45)*.7*Math.sqrt(a*d),e=(rand()-.45)*.7*Math.sqrt(d*f),c=(rand()-.1)*.55*Math.sqrt(a*f);
if(k%4===0)b=0;if(k%5===0)e=0;if(k%6===0)c=0;add([a,MODE==='no-valence'?0:b,c,d,MODE==='no-valence'?0:e,f])
}
let N=cand.length,norms=[],diag=[];for(let a of cand){let [s,h]=wedge(a,a);norms.push(Math.sqrt(s));diag.push(h/s)}
let sel=Array.from({length:initial.length},(_,i)=>i),used=new Set(sel),Ss=[],Hs=[],Ps=[],rem=new Float64Array(N).fill(1),L=[];
function addcol(j){let s=new Float64Array(N),h=new Float64Array(N),p=new Float64Array(N),k=Ss.length;for(let i=0;i<N;i++){let v=wedge(cand[i],cand[j]),z=norms[i]*norms[j];s[i]=v[0]/z;h[i]=v[1]/z}let l=Ps.map(x=>x[j]),d=Math.sqrt(Math.max(0,rem[j]));if(d<1e-5)throw Error('dependent '+j);l.push(d);L.push(l);for(let i=0;i<N;i++){let z=s[i];for(let t=0;t<k;t++)z-=l[t]*Ps[t][i];p[i]=z/d;rem[i]-=p[i]*p[i]}Ss.push(s);Hs.push(h);Ps.push(p)}
sel.forEach(addcol);
let out=[];
for(let k=sel.length;k<=lim;k++){let NN=sel.map((i,a)=>sel.map((j,b)=>Ss[b][i])),HH=sel.map((i,a)=>sel.map((j,b)=>Hs[b][i])),r=solveBasis(NN,HH);if(!r){notify({k,fail:'solve'});break}let coeff=r.q.map((q,i)=>q/norms[sel[i]]),row={k,E:r.E,sel:sel.slice(),q:coeff};out.push(row);if(k%10===0)notify({k,E:r.E,candidates:N,maxCoeff:Math.max(...coeff.map(Math.abs))});
let mx=0,next=-1;for(let i=0;i<N;i++){if(used.has(i)||rem[i]<1e-7||!Number.isFinite(rem[i]))continue;let res=0;for(let j=0;j<k;j++)res+=(Hs[j][i]-r.E*Ss[j][i])*r.q[j];let gain=res*res/rem[i]/Math.max(1,diag[i]-r.E);if(gain>mx){mx=gain;next=i}}if(next<0||k===lim)break;sel.push(next);used.add(next);addcol(next)}
return {cand:out.at(-1).sel.map(i=>cand[i]),out,last:out.at(-1),N}
}
const old=JSON.parse(require('fs').readFileSync(process.argv[2],'utf8')).at(-1);console.log(JSON.stringify(improved(old.basis,Number(process.argv[4]||120),12345678),null,2));