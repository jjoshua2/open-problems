
function diluteResponseProposal(B,a,kernel){
 let L=B.length,nu=4/L,P=mul(mul(B,inv(mul(transpose(B),B))),transpose(B)),mu=P.map((row,i)=>2*row[i]-nu),C=P.map((row,i)=>row.map((x,j)=>mu[i]*mu[j]+(i===j?2*x*(1-x):-2*x*x))),K=P.slice(0,-1).map((row,i)=>4*row[i+1]),g=1,w=1;
 function energy(A){let AC=mul(A,C),ph=0,lin=0,kin=0;for(let i=0;i<L;i++){lin+=AC[i][i];for(let j=0;j<L;j++)ph+=AC[i][j]*A[i][j]}for(let j=0;j<L-1;j++){let z=0;for(let i=0;i<L;i++)z+=(A[i][j]-A[i][j+1])**2;kin-=K[j]*Math.exp(-z/2)}return {E:kin+w*ph-2*g*lin-g*g/w*16/L,kin,ph,lin}}
 function response(A){let weight=K.map((v,j)=>v*Math.exp(-A.reduce((z,row)=>z+(row[j]-row[j+1])**2,0)/2)),M=C.map((row,i)=>row.map((x,j)=>2*w*x+1/L+(i===j?(weight[i-1]||0)+(weight[i]||0):Math.abs(i-j)===1?-weight[Math.min(i,j)]:0)));return mul(C.map(row=>row.map(x=>2*g*x)),inv(M))}
 let uniform=Array.from({length:L},()=>Array(L).fill(0)),local=Array.from({length:L},(_,i)=>Array.from({length:L},(_,j)=>i===j?a:0)),half=Array.from({length:L},(_,i)=>Array.from({length:L},(_,j)=>(kernel[Math.abs(i-j)]||0)/1e6)),A=response(uniform),A2=response(A),out=[];for(let [name,q]of [["uniform",uniform],["local",local],["halfTransfer",half],["linearResponse",A],["oneUpdate",A2]])out.push({name,A:q,e:energy(q)});return out
}
