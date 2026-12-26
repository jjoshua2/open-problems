function independentDimer(){
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
const det=A=>{if(A.length===0)return 1n;if(A.length===1)return A[0][0];return A[0].reduce((s,x,j)=>s+(j%2?-1n:1n)*x*det(A.slice(1).map(r=>r.filter((_,k)=>k!==j))),0n)};
let spectral=0,ph=0,checks=0;
function matrix(U,t,P,Q){const S=Array.from({length:16},(_,i)=>i).filter(x=>pop(x&5)===P&&pop(x&10)===Q);return S.map(y=>S.map(x=>{if(x===y)return U*BigInt((!!(x&1)&&!!(x&2)?1:0)+(!!(x&4)&&!!(x&8)?1:0));for(const [a,b] of [[0,2],[2,0],[1,3],[3,1]]){if((x&(1<<b))&&!(x&(1<<a))&&y===(x^(1<<a)^(1<<b))){const lo=Math.min(a,b),hi=Math.max(a,b);let r=0;for(let j=lo+1;j<hi;j++)r+=(x>>j)&1;return r%2?t:-t}}return 0n}))}
for(let U of [-2n,0n,3n])for(let t of[1n,2n])for(let p=0;p<=2;p++)for(let q=0;q<=2;q++){
let H=matrix(U,t,p,q),H2=matrix(U,t,2-p,2-q),D=H.length;for(let l=0n;l<=BigInt(D);l++){const d=det(H.map((r,i)=>r.map((x,j)=>(i===j?l:0n)-x)));let e;if(p===1&&q===1)e=l*(l-U)*(l*l-U*l-4n*t*t);else if(p===1||q===1){const a=p===2||q===2?U:0n;e=(l-a)**2n-t*t}else e=l-(p===2&&q===2?2n*U:0n);if(d!==e)throw Error("char");
const ds=(A,p,q)=>det(A.map((r,i)=>r.map((x,j)=>(i===j?l+U*BigInt(p+q):0n)-2n*x)));if(ds(H,p,q)!==ds(H2,2-p,2-q))throw Error("PH");checks++}spectral++;ph++}
const coeff=[];for(let M of [2,4,6,8]){let h=M/2,F=Array.from({length:M+1},()=>Array(M+1).fill(0n)),w=[[1n,2n,3n],[4n,7n,4n],[3n,2n,1n]];
function run(i,p,q,z){if(i===h){F[p][q]+=z;return}for(let a=0;a<3;a++)for(let b=0;b<3;b++)run(i+1,p+a,q+b,z*w[a][b])}
run(0,0,0,1n);let s=0n,c=0n;for(let p=0;p<=M;p++)for(let q=0;q<=M;q++){if(F[p][q]!==F[M-p][M-q])throw Error("reflection");s+=F[p][q];c+=F[p][q]**2n}if(c*BigInt((M+1)**2)<s*s)throw Error("CS");coeff.push([M,String(c),String(s*s)])}
return {spectra:spectral,reflectionRanks:ph,coefficientControls:coeff,determinantEvaluations:checks}}
