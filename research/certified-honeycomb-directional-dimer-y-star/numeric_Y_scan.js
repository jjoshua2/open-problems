
// exact integer SPD via proposed Cholesky & integer row-dominance, all hosted JS
function assert(x,m){if(!x)throw Error(m||"assert")}
function bits(x){let c=0;while(x){c+=x&1;x>>=1}return c}
function matrix(n,Nup){let S=Array.from({length:1<<n},(_,i)=>i).filter(i=>bits(i)===Nup),at=new Map(S.map((s,i)=>[s,i]));return {S,at,n:S.length,A:Array.from({length:S.length},()=>new Int32Array(S.length))}}
function ss4(X,i,j,c){for(let k=0;k<X.n;k++){const s=X.S[k],f=((s>>i)^(s>>j))&1;X.A[k][k]+=c*(1-2*f);if(f)X.A[X.at.get(s^((1<<i)|(1<<j)))][k]+=2*c}}
function certify(X,D,delta){const n=X.n,Q=Array.from({length:n},()=>new Float64Array(n));for(let i=0;i<n;i++){for(let j=0;j<=i;j++){let x=X.A[i][j]/D-(i===j?delta:0);for(let k=0;k<j;k++)x-=Q[i][k]*Q[j][k];if(i===j){assert(x>0,"chol proposal "+i+" "+x);Q[i][j]=Math.sqrt(x)}else Q[i][j]=x/Q[j][j]}}
 const scale=1n<<26n,q=Q.map((r,i)=>Array.from(r.slice(0,i+1),v=>BigInt(Math.round(v*Number(scale))))),res=Array(n).fill(0n),diag=Array(n).fill(0n),den=BigInt(D),ss=scale*scale;
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let g=0n;for(let k=0;k<=j;k++)g+=q[i][k]*q[j][k];assert(X.A[i][j]===X.A[j][i]);let e=BigInt(X.A[i][j])*ss-den*g;if(i===j)diag[i]=e;else{e=e<0n?-e:e;res[i]+=e;res[j]+=e}}
 let min=null;for(let i=0;i<n;i++){let d=diag[i]-res[i];assert(d>0n,"DD fail "+i+" "+d);if(min===null||d<min)min=d}
 return min.toString()
}

let X=matrix(10,5);let stars=[[0,[1,2,3]]],next=4;for(let k=0;k<3;k++){let ns=[];for(let i=0;i<3;i++)ns.push(i===k?0:next++);stars.push([k+1,ns])}
function matrixK(g,t){X.A=Array.from({length:X.n},()=>new Float64Array(X.n));for(const [c,ns]of stars){for(let i=0;i<3;i++)ss4(X,c,ns[i],(.5+(i===0?t:i===1?-t:0))/4);for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)ss4(X,ns[i],ns[j],g/4)}}
function pd(L){const n=X.n,Q=Array.from({length:n},()=>new Float64Array(n));for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let x=X.A[i][j]-(i===j?L:0);for(let k=0;k<j;k++)x-=Q[i][k]*Q[j][k];if(i===j){if(x<=0)return false;Q[i][j]=Math.sqrt(x)}else Q[i][j]=x/Q[j][j]}return true}
for(const [g,U] of [[.25,-.426719952],[.3,-.417390351]]){let best=[100];for(const t of [.4,.5,.6,.7,.75,.8,.9,1,1.2,1.5,2]){matrixK(g,t);let l=-20,u=0;for(let i=0;i<20;i++){let m=(l+u)/2;if(pd(m))l=m;else u=m}let cap=((4*U-l)/(8*t))**2;if(cap<best[0])best=[cap,t,l];text({g,t,L:l,cap})}text({best})}
