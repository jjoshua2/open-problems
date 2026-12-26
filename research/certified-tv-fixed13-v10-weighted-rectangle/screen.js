function screen(nx,ny,V,mu,wx,wy,iters){
let n=nx*ny,D=1<<n,edges=[];for(let x=0;x<nx;x++)for(let y=0;y<ny;y++){let i=x*ny+y;if(x<nx-1)edges.push([i,i+ny,wx[x][y]]);if(y<ny-1)edges.push([i,i+1,wy[x][y]])}let S=wx.flat().reduce((a,b)=>a+b,0);if(S!==wy.flat().reduce((a,b)=>a+b,0))throw Error("weights");
let diag=new Float64Array(D),adj=Array.from({length:D},()=>[]),groups=Array.from({length:n+1},()=>[]);for(let x=0;x<D;x++){let p=x,q=0;while(p){p&=p-1;q++}groups[q].push(x);for(let [i,j,w] of edges){let a=(x>>i)&1,b=(x>>j)&1;diag[x]+=w*(V*a*b-mu*(a+b)/2);if(a!==b)adj[x].push([x^(1<<i)^(1<<j),w])}}
let u=new Float64Array(D).fill(1),v=new Float64Array(D),shift=(V+Math.abs(mu)+2)*2*S;
for(let it=0;it<iters;it++)for(let g of groups){let max=0;for(let x of g){let y=(shift-diag[x])*u[x];for(let [j,w] of adj[x])y+=w*u[j];v[x]=y;max=Math.max(max,y)}for(let x of g)u[x]=v[x]/max}
let row=groups.map(g=>Math.min(...g.map(x=>{let a=diag[x];for(let [j,w] of adj[x])a-=w*u[j]/u[x];return a})));return {nx,ny,V,mu,wx,wy,S,row,floor:Math.min(...row)/S+2*mu*13/36}
}
function signed(nx,ny,V,mu,wx,wy,target,rho=13/36){let n=nx*ny,D=1<<n,edges=[];for(let x=0;x<nx;x++)for(let y=0;y<ny;y++){let i=x*ny+y;if(x<nx-1)edges.push([i,i+ny,wx[x][y]]);if(y<ny-1)edges.push([i,i+1,wy[x][y]])}let S=wx.flat().reduce((a,b)=>a+b,0);if(S!==wy.flat().reduce((a,b)=>a+b,0))throw Error("weights");
let groups=Array.from({length:n+1},()=>[]),bits=x=>{let n=0;while(x){x&=x-1;n++}return n};for(let x=0;x<D;x++)groups[bits(x)].push(x);
const floor=S*(target-2*mu*rho);let out=[];for(let p=0;p<=n;p++){let g=groups[p],idx=new Map(g.map((x,i)=>[x,i])),d=g.length,A=Array.from({length:d},()=>new Float64Array(d));for(let i=0;i<d;i++){let x=g[i];for(let [u,v,w]of edges){let a=(x>>u)&1,b=(x>>v)&1;A[i][i]+=w*(V*a*b-mu*(a+b)/2);if(a!==b){let mask=((1<<v)-(1<<(u+1)));let sign=bits(x&mask)%2?-1:1;A[idx.get(x^(1<<u)^(1<<v))][i]-=sign*w}}A[i][i]-=floor}
let min=Infinity,fail=false;for(let i=0;i<d&&!fail;i++)for(let j=0;j<=i;j++){let z=A[i][j];for(let k=0;k<j;k++)z-=A[i][k]*A[j][k];if(i===j){min=Math.min(min,z);if(z<=0){fail=true;break}A[i][j]=Math.sqrt(z)}else A[i][j]=z/A[j][j]}
out.push({p,d,min,fail});}return {nx,ny,V,mu,target,S,wx,wy,out,pass:out.every(x=>!x.fail)}}
