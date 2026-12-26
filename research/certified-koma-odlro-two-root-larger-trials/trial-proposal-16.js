function trial(L,outer=8,inner=100){
let n=4*L,N=1<<n,edge=[],ext=[],xyz=i=>[i%2,(i>>1)%2,i>>2],site=(x,y,z)=>x+2*y+4*z;for(let i=0;i<n;i++){let [x,y,z]=xyz(i);if(x===0)edge.push([i,site(1,y,z)]);if(y===0)edge.push([i,site(x,1,z)]);if(z+1<L)edge.push([i,site(x,y,z+1)]);ext.push(2+(z===0||z===L-1?1:0))}
let transitions=new Int32Array(N*edge.length).fill(-1);for(let s=0;s<N;s++)for(let a=0;a<edge.length;a++){let [i,j]=edge[a];if(((s>>i)^(s>>j))&1)transitions[s*edge.length+a]=s^(1<<i)^(1<<j)}let q=new Float64Array(N).fill(1/Math.sqrt(N)),v=new Float64Array(N),m=new Float64Array(n).fill(1),shift=edge.length+n*3;for(let it=0;it<outer;it++){
for(let k=0;k<inner;k++){let norm=0;for(let s=0;s<N;s++){let z=shift*q[s];for(let a=0;a<edge.length;a++){let j=transitions[s*edge.length+a];if(j>=0)z+=q[j]};for(let i=0;i<n;i++)z+=ext[i]*m[i]/2*q[s^(1<<i)];v[s]=z;norm+=z*z;}norm=Math.sqrt(norm);for(let s=0;s<N;s++)v[s]/=norm;[q,v]=[v,q]}
m.fill(0);for(let i=0;i<n;i++)for(let s=0;s<N;s++)m[i]+=q[s]*q[s^(1<<i)];
}
let p=Array.from(q,x=>Math.round(x*1e9));let D=p.reduce((x,y)=>x+BigInt(y)**2n,0n),intern=0n,M=[];for(let[i,j]of edge)for(let s=0;s<N;s++)if(((s>>i)^(s>>j))&1)intern+=BigInt(p[s])*BigInt(p[s^(1<<i)^(1<<j)]);for(let i=0;i<n;i++){let z=0n;for(let s=0;s<N;s++)z+=BigInt(p[s])*BigInt(p[s^(1<<i)]);M.push(z)}
// explicit periodic block cross pairing: X,Y neighbor identical corresponding flipped coordinate, Z connects end planes.
let outside=0n;for(let i=0;i<n;i++){let[x,y,z]=xyz(i);outside+=M[i]*M[site(1-x,y,z)]+M[i]*M[site(x,1-y,z)];if(z===0||z===L-1)outside+=M[i]*M[site(x,y,L-1-z)]}
let num=-(4n*D*intern+outside),den=4n*BigInt(n)*D*D;return {L,n,N,edge,ext,D:String(D),intern:String(intern),M:M.map(String),outside:String(outside),num:String(num),den:String(den),energy:Number(num)/Number(den),p};}
