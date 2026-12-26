function audit(F,M){
let E=JSON.parse(F['expected.json']),assert=(x,s)=>{if(!x)throw Error(s)},N=100,D=[0,1].map(d=>Array.from({length:50},(_,i)=>[(2*i+d)%N,(2*i+d+1)%N]));
// Parity union-find overlap. Each component gives one free bit, all constraints opposite.
// Choose root bit 0; total oriented down-first sign independent of root choice (even loop).
function overlap(A,B){let p=Array.from({length:N},(_,i)=>i),v=Array(N).fill(0);function find(i){if(p[i]===i)return [i,0];let [r,z]=find(p[i]);v[i]^=z;p[i]=r;return [r,v[i]]}
for(let [a,b] of [...A,...B]){let [x,s]=find(a),[y,t]=find(b);if(x===y)assert((s^t)===1,'odd loop');else{p[x]=y;v[x]=s^t^1}}
let count=new Map(),sign=0;for(let i=0;i<N;i++){let [r]=find(i);count.set(r,0)}for(let [a,b] of [...A,...B]){let [r,z]=find(a);sign^=z;count.set(r,count.get(r)+1)}assert([...count.values()].every(x=>x%2===0),'orientation invariance');return (sign?-1n:1n)*(1n<<BigInt(count.size))}
function swapped(A,i){let j=(i+2)%N;return A.map(([a,b])=>[a===i?j:a===j?i:a,b===i?j:b===j?i:b])}
let G=[],W=[],W2=[],T=D.map(A=>Array.from({length:N},(_,i)=>swapped(A,i)));
for(let a=0;a<2;a++){G[a]=[];W[a]=[];W2[a]=[];for(let b=0;b<2;b++){let g=overlap(D[a],D[b]),s=0n,t=0n,z=0n;for(let i=0;i<N;i++){s+=overlap(D[a],T[b][i]);t+=overlap(T[a][i],D[b]);for(let j=0;j<N;j++)z+=overlap(T[a][i],T[b][j])}G[a][b]=g;W[a][b]=2n*s-100n*g;W2[a][b]=4n*z-200n*(s+t)+10000n*g}}
for(let [a,k] of [[G,'G'],[W,'W'],[W2,'W2']])assert(a.flat().map(String).join()===E.dimer[k].flat().join(),'overlap '+k);
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a},R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let g=gcd(a,b);if(b<0n)g=-g;return [a/g,b/g]},add=([a,b],[c,d])=>R(a*d+b*c,b*d),sub=(x,[a,b])=>add(x,[-a,b]),mul=([a,b],[c,d])=>R(a*c,b*d),div=([a,b],[c,d])=>R(a*d,b*c),lt=([a,b],[c,d])=>a*d<c*b,ceil=([a,b])=>String(a<0n?a*10n**12n/b:(a*10n**12n+b-1n)/b),sq=a=>mul(a,a),eq=(x,y)=>x.map(String).join()===y.join();
let rows=[];
for(let k=0;k<5;k++){let {j}=E.rows[k],r=E.rows[k],base=R(BigInt(M.mats[k].H[0][0]),8n*BigInt(M.mats[k].G[0][0])),U=R(BigInt(M.rays[k][2].energy),8n*BigInt(M.rays[k][2].norm));assert(eq(base,E.baseRows[k].U)&&eq(U,r.U),'energy total');
 let vals=[1n,-1n].map(s=>{let g=G[0][0]+s*G[0][1],w=R(W[0][0]+s*W[0][1],g),w2=R(W2[0][0]+s*W2[0][1],g),d=R(j-5,10);return {L:add(R(-75,2),mul(R(1,4),mul(d,w))),B:mul(R(1,16),mul(sq(d),sub(w2,sq(w))))}});
 let L=lt(vals[0].L,vals[1].L)?vals[0].L:vals[1].L,B=lt(vals[0].B,vals[1].B)?vals[1].B:vals[0].B,gap=sub(L,U),cap=div(B,add(B,sq(gap)));
 assert(eq(L,r.L)&&eq(B,r.B)&&eq(gap,r.gap)&&ceil(cap)===r.groundCap,'Schur');
 let thermal=[];for(let t of r.thermal){let T=R(...t.T),x=div(gap,mul(R(3),T)),S=10n**100n,a=x[0]*S/x[1],term=S,sum=S;for(let n=1;n<=450;n++){term=term*a/(S*BigInt(n));sum+=term}
 let tail=R((1n<<100n)*S,sum);if(lt(R(1),tail))tail=R(1);let low=div(B,add(B,sq(mul(gap,R(2,3))))),p=add(low,mul(sub(R(1),low),tail)),strict=lt(p,R(1));assert(ceil(p)===t.upper&&ceil(tail)===t.tail&&strict===t.strict,'thermal');thermal.push({T:t.T,upper:ceil(p),tail:ceil(tail),strict})}
 rows.push({j,base:base.map(String),U:U.map(String),L:L.map(String),B:B.map(String),ground:ceil(cap),thermal})
}
return {G:G.map(a=>a.map(String)),W:W.map(a=>a.map(String)),W2:W2.map(a=>a.map(String)),rows}
}