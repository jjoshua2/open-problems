function altLiteral(){
const n=16,I=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j))),M=(A,B)=>A.map(row=>B[0].map((_,j)=>row.reduce((s,v,k)=>s+v*B[k][j],0))),L=(A,B,a=1,b=1)=>A.map((r,i)=>r.map((v,j)=>a*v+b*B[i][j])),S=(A,k)=>A.map(r=>r.map(v=>v*k)),tr=A=>A.reduce((s,r,i)=>s+r[i],0),ass=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error('matrix')};
const swap=(a,b)=>I.map((r,i)=>r.map((v,j)=>2*+(i===(j^((((j>>a)^(j>>b))&1)*((1<<a)|(1<<b)))))-v));
let C=L(L(swap(0,1),swap(0,2)),swap(0,3)),J=L(S(I,9),S(L(L(swap(1,2),swap(1,3)),swap(2,3)),2));
let P=[L(I,J,15,-1),L(J,I,1,-3)],out=[];
const flip=A=>I.map((r,i)=>r.map((_,j)=>{let a=i^1,b=j^1;return ((i^j)&1?-1:1)*A[(a&~1)|(b&1)][(b&~1)|(a&1)]}));
ass(flip(C),S(C,-1));ass(flip(J),J);
for(let k=0;k<2;k++){let a=k?-5:-3,b=k?3:1,d=b-a,p=P[k],Q=L(p,M(C,p),b,-1),R=L(M(C,p),p,1,-a);ass(M(Q,Q),S(Q,12*d));ass(M(R,R),S(R,12*d));ass(M(Q,R),S(I,0));ass(M(C,Q),S(Q,a));ass(M(C,R),S(R,b));ass(flip(Q),L(p,M(C,p),b,1));out.push({r:k,lower:tr(Q)/(12*d),upper:tr(R)/(12*d),flipLowerNumeratorEigen:[b+a,b+b],control:k?{negativeRank:3,negativeNumerator:b+a,denominator:12*d*3}:null})}
const geometry=[];for(let L of [4,5,7,8,11]){let N=2*L*L,mod=x=>((x%L)+L)%L,id=(x,y,a)=>2*(mod(x)+mod(y)*L)+a,adj=Array.from({length:N},()=>[]);for(let x=0;x<L;x++)for(let y=0;y<L;y++){let a=id(x,y,0);for(let [dx,dy]of [[0,0],[-1,0],[0,-1]]){let b=id(x+dx,y+dy,1);adj[a].push(b);adj[b].push(a)}}let nn=new Map,nnn=new Map,vis=Array(N).fill(0),key=(a,b)=>a<b?a+','+b:b+','+a;for(let i=0;i<N;i++){let a=adj[i];if(new Set(a).size!==3)throw Error('alias');vis[i]++;for(let j of a){vis[j]++;let k=key(i,j);nn.set(k,(nn.get(k)||0)+1)}for(let u=0;u<3;u++)for(let v=u+1;v<3;v++){let k=key(a[u],a[v]);nnn.set(k,(nnn.get(k)||0)+1)}}if(nn.size!==3*N/2||nnn.size!==3*N||[...nn.values()].some(x=>x!==2)||[...nnn.values()].some(x=>x!==1)||vis.some(x=>x!==4))throw Error('geo');geometry.push({L,N,nn:nn.size,nnn:nnn.size,vis:4})}
return{out,geometry}
}