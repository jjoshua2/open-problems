function independent474(inputs,prior,auth,mode){
const S=10n**55n,M=1000000n,T=10n**12n,fl=(n,d)=>n/d-(n<0n&&n%d?1n:0n),ce=(n,d)=>-fl(-n,d),I=(n,d=1n)=>[fl(n*S,d),ce(n*S,d)],A=(x,y)=>[x[0]+y[0],x[1]+y[1]],N=x=>[-x[1],-x[0]],sub=(x,y)=>A(x,N(y)),sc=(x,n)=>n>=0n?[x[0]*n,x[1]*n]:[x[1]*n,x[0]*n],mul=(x,y)=>{let v=[x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1]].sort((a,b)=>a<b?-1:a>b?1:0);return[fl(v[0],S),ce(v[3],S)]},div=(x,y)=>{ck(y[0]>0n,'div');return mul(x,[fl(S*S,y[1]),ce(S*S,y[0])])};
function ck(x,m){if(!x)throw Error(m)}
function isqrt(n){if(n<2n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let b=(a+n/a)/2n;if(b>=a)return a;a=b}}
function root(n,d){ck(n>=0n&&d>0n,'root');let r=isqrt(n*S*S/d);return[r,r*r*d===n*S*S?r:r+1n]}
function atan(q,k){let s=[0n,0n];for(let i=0;i<k;i++){let v=I(1n,BigInt(2*i+1)*q**BigInt(2*i+1));s=A(s,i%2?N(v):v)}let rem=I(1n,BigInt(2*k+1)*q**BigInt(2*k+1));return k%2?[s[0]-rem[1],s[1]]:[s[0],s[1]+rem[1]]}
let pi=sub(sc(atan(5n,112),16n),sc(atan(239n,32),4n)),piR=[isqrt(pi[0]*S),isqrt(pi[1]*S)+1n],C=div(I(2n),piR);
let pairs=[];for(let i=0;i<4;i++)for(let j=i;j<4;j++)pairs.push([i,j]);let P=[[0,1,2,3],[1,0,2,3],[0,1,3,2],[1,0,3,2]],sg=[1n,-1n,-1n,1n],un=a=>{let r=Array(16);for(let k=0;k<10;k++){let [i,j]=pairs[k];r[4*i+j]=r[4*j+i]=BigInt(a[k])}return r},perm=(a,p)=>Array.from({length:16},(_,i)=>a[4*p[i>>2]+p[i&3]]),key=a=>a.join(','),canonical=a=>P.map(p=>key(perm(a,p))).sort()[0];
function inverse(A){let W=Array.from({length:4},(_,i)=>Array.from({length:8},(_,j)=>j<4?A[i*4+j]:BigInt(j-4===i))),prev=1n;
 for(let k=0;k<4;k++){let p=W[k][k];ck(p>0n,'SPD');for(let i=0;i<4;i++)if(i!==k){let x=W[i][k];for(let j=0;j<8;j++)if(j!==k){let r=p*W[i][j]-x*W[k][j];ck(r%prev===0n,'fraction free');W[i][j]=r/prev}W[i][k]=0n}prev=p}
 let J=W.flatMap(r=>r.slice(4));for(let i=0;i<4;i++)for(let j=0;j<4;j++){ck(W[i][j]===(i===j?prev:0n),'reduction');let z=0n;for(let k=0;k<4;k++)z+=A[4*i+k]*J[4*k+j];ck(z===(i===j?prev:0n),'inverse')}
 return {det:prev,J}}
let primCount=0;
function ketPrep(b){let sq=Array(16).fill(0n),tr=0n;for(let i=0;i<4;i++){tr+=b[5*i];for(let j=0;j<4;j++)for(let k=0;k<4;k++)sq[4*i+j]+=b[4*i+k]*b[4*k+j]}return{b,sq,tr}}
function prim(a,b0){let {b,sq,tr}=b0,{det,J}=inverse(a.map((x,i)=>x+b[i])),N0=root(M**12n,det**3n),z=0n;for(let i=0;i<4;i++)for(let j=0;j<4;j++)z+=sq[4*i+j]*J[4*j+i];let E=I(3n*(tr*det-z),M*det);for(let i=0;i<4;i++)E=sub(E,sc(mul(C,root(det,M*J[5*i])),4n));for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)E=A(E,mul(C,root(det,M*(J[5*i]+J[5*j]-2n*J[4*i+j]))));primCount++;return {G:N0,H:mul(N0,E)}}
let seed=inputs.find(x=>x.label==='seed354'),old=prior.find(x=>x.label==='ablation354');ck(JSON.stringify(seed.basis)===JSON.stringify(old.basis)&&JSON.stringify(seed.q)===JSON.stringify(old.q),'prior seed');
let group=[seed,...inputs.filter(x=>x.label.startsWith(mode))],last=group.at(-1),basis=last.basis.map(un),n=basis.length,perms=basis.map(a=>P.map(p=>ketPrep(perm(a,p))));for(let a of basis)inverse(a);
let ws=group.map(x=>{let z=x.basis.length;ck(x.scale===1000000&&x.q.length===z&&JSON.stringify(x.basis)===JSON.stringify(last.basis.slice(0,z)),'prefix');return{label:x.label,z,q:x.q.map(BigInt),G:[0n,0n],H:[0n,0n],coupled:x.basis.filter(a=>[1,3,5,8].some(k=>BigInt(a[k])!==0n)).length}});
for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let g=[0n,0n],h=[0n,0n];for(let k=0;k<4;k++){let v=prim(basis[i],perms[j][k]);g=A(g,sc(v.G,sg[k]));h=A(h,sc(v.H,sg[k]))}for(let r of ws)if(i<r.z){let w=r.q[i]*r.q[j]*BigInt(i===j?1:2);r.G=A(r.G,sc(g,w));r.H=A(r.H,sc(h,w))}}
let results=ws.map(x=>{let E=div(x.H,x.G),ticks=[fl(E[0]*T,S),ce(E[1]*T,S)].map(String);return{label:x.label,basis:x.z,coupled:x.coupled,G:x.G.map(String),H:x.H.map(String),E:E.map(String),ticks}}),intersections=0;
for(let i=0;i<results.length;i++){let a=results[i],b=auth.results[i];ck(a.label===b.label&&a.basis===b.basis&&JSON.stringify(a.ticks)===JSON.stringify(b.ticks)&&a.coupled===b.coupled,'ticks '+a.label);for(let k of ['G','H','E']){let x=a[k].map(z=>BigInt(z)*10n**5n),y=b[k].map(BigInt);ck(x[0]<=y[1]&&y[0]<=x[1],'intersection '+a.label+' '+k);intersections++}}
return {precision:55,mode,n,primCount,relativeWedgeTerms:primCount,fullWedgeTerms:primCount*4,intersections,pi:pi.map(String),results}}

if(typeof module!=='undefined')module.exports={independent474};
