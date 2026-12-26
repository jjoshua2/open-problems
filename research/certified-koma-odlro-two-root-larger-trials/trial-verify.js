function verifyTrial(L,p){
let n=4*L,N=1<<n;if(p.length!==N||p.some(x=>!Number.isSafeInteger(x)||x<=0))throw Error('q');let xyz=i=>[i%2,(i>>1)%2,i>>2],site=(x,y,z)=>x+2*y+4*z,edge=[];for(let i=0;i<n;i++){let[x,y,z]=xyz(i);for(let[d,len]of [[0,2],[1,2],[2,L]]){let a=[x,y,z];if(a[d]+1>=len)continue;a[d]++;edge.push([i,site(...a)])}}
let Q=p.map(BigInt),D=Q.reduce((a,b)=>a+b*b,0n),M=Array(n).fill(0n),intern=0n;for(let i=0;i<n;i++)for(let s=0;s<N;s++)M[i]+=Q[s]*Q[s^(1<<i)];for(let[i,j]of edge)for(let s=0;s<N;s++)if(((s>>i)^(s>>j))&1)intern+=Q[s]*Q[s^(1<<i)^(1<<j)];
let crossing=0n;for(let i=0;i<n;i++){let[x,y,z]=xyz(i);if(x===1)crossing+=M[i]*M[site(0,y,z)];if(y===1)crossing+=M[i]*M[site(x,0,z)];if(z===L-1)crossing+=M[i]*M[site(x,y,0)]}
let num=-(2n*D*intern+crossing),den=2n*BigInt(n)*D*D;if(edge.length!==3*n-(4*L+4))throw Error('edge count');return {L,n,N,D:String(D),M:M.map(String),intern:String(intern),crossing:String(crossing),num:String(num),den:String(den)}}
