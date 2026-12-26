// Node stdlib. Input args weak.json strong.json; arrays positive decimal integer strings.
const fs=require('fs'), assert=require('assert/strict');
const M=18,D=10n**12n,N=5,occ=[],codes=[];
function rec(n,a){if(a.length===N){occ.push(a);codes.push(a.reduce((s,v,i)=>s+v*32**i,0));return}for(let i=0;i<=n;i++)rec(n-i,[...a,i])}rec(M,[]);
assert.equal(occ.length,33649);const ix=new Map(codes.map((x,i)=>[x,i]));assert.equal(ix.size,33649);
const A=occ.map((a,i)=>{let n=a.reduce((x,y)=>x+y),p=a.reduce((x,y,k)=>x+(k+1)*y,0)%6;let up=[],down=[],sch=[];for(let j=0;j<N;j++){up.push(ix.get(codes[i]+32**j)??-1);down.push(a[j]?ix.get(codes[i]-32**j):-1);if(n===M)for(let k=0;k<N;k++){let m=a[k]+(j===k?1:0);if(m)sch.push([ix.get(codes[i]+32**j-32**k),m]);}}return[n,n-[2,1,-1,-2,-1,1][p],up,down,sch]});
assert.equal(A.filter(x=>x[0]===M).length,7315);
const fac=[1n];for(let i=1;i<=M;i++)fac.push(fac.at(-1)*BigInt(i));
function verify(q,G,t,l,u){let B=6n*D*D,C=G*G,E=l*B+C*D,S=t*B-E;
assert(S>0n);assert(19n*B>5n*C);assert(17n*D>=t);assert((17n*D-t)**2n*B>=4n*95n*C*D*D);
assert.equal(q.length,A.length);assert(q.every(x=>x>0n));let norm=0n,energy=0n,bad=0,min=null,swappedBad=0,schlinks=0,lowlinks=0;
let power=Array.from({length:M+1},(_,n)=>C**BigInt(n)*B**BigInt(M-n));let Ep=u*B+C*D,Sp=t*B-Ep;
for(let j=0;j<A.length;j++){let [n,di,up,down,sch]=A[j];let U=0n,V=0n,Z=0n;for(let k=0;k<N;k++){if(up[k]>=0){U+=q[up[k]];lowlinks++}if(down[k]>=0)V+=BigInt(occ[j][k])*q[down[k]]}for(let[k,m] of sch){assert(k!==undefined);Z+=BigInt(m)*q[k];schlinks++}
let H=BigInt(di)*B*q[j]-C*U-B*V;
let delta=(D*H-E*q[j])*S-C*D*D*B*Z;if(delta<0n)bad++;if(min===null||delta<min)min=delta;
if((D*H-Ep*q[j])*Sp-C*D*D*B*Z<0n)swappedBad++;
const f=occ[j].reduce((s,x)=>s*fac[x],1n);assert.equal(fac[M]%f,0n);let w=power[n]*(fac[M]/f);norm+=w*q[j]*q[j];energy+=w*q[j]*H;}
let h=energy-C*norm,den=B*norm;assert.equal(bad,0);assert(D*h<=u*den);assert(D*h>l*den);assert(swappedBad>0);return {bad,min:String(min),pass:true,L:String(l),U:String(u),num:String(h),den:String(den),EApprox:String(h*10n**24n/den),n:A.length,swappedBad,schlinks,lowlinks}}
const configs=[[1000000000000n,9000000000000n,-2471477664240n,-2471477664238n],[1414213562370n,5700000000000n,-3000756231017n,-3000756231014n]];
const results=configs.map((x,i)=>verify(JSON.parse(fs.readFileSync(process.argv[2+i],'utf8')).map(BigInt),...x));console.log(JSON.stringify(results,null,2));
