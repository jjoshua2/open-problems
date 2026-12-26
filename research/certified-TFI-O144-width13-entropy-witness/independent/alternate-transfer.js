function independent(L,P,Q,h){
const S=1<<L,K=2*S,N=L*L,weights=[P,Q].map(([a,b])=>[BigInt(a)**2n,BigInt(b)**2n,BigInt(a)*BigInt(b)]),edges=[];
for(let y=0;y<L;y++)for(let x=0;x<L;x++){let i=y*L+x;for(let [dx,dy,k]of [[1,0,0],[0,1,0],[-1,1,1],[1,1,1]])if(x+dx>=0&&x+dx<L&&y+dy<L)edges.push([i,(y+dy)*L+x+dx,k]);}
let B=edges.filter(x=>x[2]===0).length;if(B!==2*L*(L-1)||edges.length!==B+2*(L-1)**2)throw Error("edges");
function part(hole,mark){
let hf=1n;let e=(a,b,t)=>{if(a===hole||b===hole)return [1n,1n];return weights[t].slice(0,2)};for(let [a,b,t]of edges)if(a===hole||b===hole)hf*=weights[t][2];
let F=Array(S).fill(0n),D=mark?Array(S).fill(0n):null;
let w=Array.from({length:L-1},(_,i)=>e(i,i+1,0));for(let x=0;x<S;x++){let z=1n,m=0;for(let i=0;i<L-1;i++){let b=((x>>i)^(x>>(i+1)))&1;z*=w[i][b];m+=1-b;}F[x]=z;if(mark)D[x]=BigInt(m)*z;}
for(let r=1;r<L;r++){
let V=[],H=[],A=[],C=[];for(let i=0;i<L;i++){let a=r*L+i,b=a-L;V.push(e(a,b,0));H.push(i?e(a,a-1,0):[1n,1n]);A.push(i?e(a,b-1,1):[1n,1n]);C.push(i+1<L?e(a,b+1,1):[1n,1n]);}
let f=Array(K).fill(0n),d=mark?Array(K).fill(0n):null;
for(let old=0;old<S;old++){let a=old&1,b=(old>>1)&1;for(let y=0;y<2;y++){let j=(old&~1)|y|(a<<L),w=V[0][a^y]*C[0][b^y];f[j]+=F[old]*w;if(mark)d[j]+=(D[old]+BigInt(1-(a^y))*F[old])*w;}}
for(let col=1;col<L;col++){let nf=Array(K).fill(0n),nd=mark?Array(K).fill(0n):null,m=1<<col;for(let x=0;x<K;x++){if(f[x]===0n)continue;let a=(x>>col)&1,b=(x>>(col-1))&1,c=(x>>(col+1))&1,p=x>>L;for(let y=0;y<2;y++){let j=(x&~(m|S))|(y<<col)|(a<<L),w=V[col][a^y]*H[col][b^y]*A[col][p^y]*C[col][c^y];nf[j]+=f[x]*w;if(mark)nd[j]+=(d[x]+BigInt(2-(a^y)-(b^y))*f[x])*w;}}f=nf;d=nd;}
F=Array.from({length:S},(_,j)=>f[j]+f[j+S]);D=mark?Array.from({length:S},(_,j)=>d[j]+d[j+S]):null;
}
return {Z:F.reduce((a,b)=>a+b,0n),M:mark?D.reduce((a,b)=>a+b,0n):0n,hf};
}
let {Z,M}=part(-1,true),X=0n,holes=[],visited=new Set;for(let y=0;y<L;y++)for(let x=0;x<L;x++){let i=y*L+x;if(visited.has(i))continue;let orbit=new Set([i]);let queue=[i];for(let j of queue){let a=j%L,b=Math.floor(j/L);for(let k of [a+(L-1-b)*L,(L-1-a)+b*L,b+a*L])if(!orbit.has(k)){orbit.add(k);queue.push(k);}}
for(let j of orbit)visited.add(j);let r=Math.floor(i/L),c=i%L;if(r>c)throw Error("rep");let z=part(i,false);X+=z.Z*z.hf*BigInt(orbit.size);holes.push([r,c,orbit.size,String(z.Z),String(z.hf)]);}
if(visited.size!==N)throw Error('orbit');let hn=BigInt(h[0]),hd=BigInt(h[1]);return {Z:String(Z),M:String(M),X:String(X),num:String(hd*(BigInt(B)*Z-2n*M)-hn*X),den:String(hd*BigInt(N)*Z),holes};
}