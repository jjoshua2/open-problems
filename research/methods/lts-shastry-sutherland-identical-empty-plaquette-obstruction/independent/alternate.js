function peer(){
let out=[]; const N=128n, D=30000n*N**3n;
for(let [g,G] of [[6793n,1140n],[7000n,999n],[7050n,899n]]){
let min=null,cell=null,fail=0;for(let i=0n;i<N;i++)for(let j=0n;j<N;j++){
// Independently combine endpoint fractions in common denominator.
let L0=2500n,L1=2n*g-10000n, B0=15000n,B1=3n*(2n*g-10000n)/2n;
if(L1<L0||B1>B0)throw Error('monotone');
let A=4n*(L0*N+(L1-L0)*(j+1n))*(i+1n)*(N-i), B=(B0*N+(B1-B0)*j)*(i+1n)**2n;
let M=G*(D/10000n)+g*i*(D/(10000n*N))-A-B,Z=M*M-4n*A*B;if(M<0n||Z<0n)fail++;if(min===null||Z<min){min=Z;cell=[String(i),String(j)]}
}
out.push({g:String(g),G:String(G),cells:String(N*N),min:String(min),cell,fail,strict:!fail&&2n*g+G<15000n});
}
const n=16,I=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j))),add=(A,B)=>A.map((r,i)=>r.map((v,j)=>v+B[i][j])),sc=(A,k)=>A.map(r=>r.map(v=>v*k)),mm=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,v,k)=>s+v*B[k][j],0))),tr=A=>A.reduce((s,r,i)=>s+r[i],0),assert=(b,m)=>{if(!b)throw Error(m)},eq=(A,B)=>assert(JSON.stringify(A)===JSON.stringify(B),'matrix'),swap=(a,b)=>I.map((r,i)=>r.map((v,j)=>2*+(i===(j^((((j>>a)^(j>>b))&1)*((1<<a)|(1<<b)))))-v));
let C=[swap(0,1),swap(0,2),swap(3,1),swap(3,2)].reduce(add),vals=[-8,-4,0,4],ranks=[],q=Array(16).fill(0);q[6]=q[9]=2;for(let i of [3,5,10,12])q[i]=-1;
for(let x of vals){let p=I,den=1;for(let y of vals.filter(y=>y!==x)){p=mm(p,add(C,sc(I,-y)));den*=x-y}eq(mm(C,p),sc(p,x));eq(mm(p,p),sc(p,den));ranks.push(tr(p)/den);if(x===-8)eq(sc(p,12),q.map(a=>q.map(b=>a*b*den)));}
assert(ranks.reduce((a,b)=>a+b,0)===16,'complete');
let qnorm=q.reduce((s,x)=>s+x*x,0),v=[[1,0,0,1],[0,1,1,0],[1,0,0,-1],[0,1,-1,0]],cov=v.map(a=>v.map(b=>q.reduce((s,z,m)=>s+z*z*a.reduce((r,c,k)=>r+c*(1-2*((m>>k)&1)),0)*b.reduce((r,c,k)=>r+c*(1-2*((m>>k)&1)),0),0)));
let geo=[];for(let L of [4,6,8,10]){let m=L/2,id=(x,y)=>((x+L)%L)*L+(y+L)%L,key=(a,b)=>a<b?a+','+b:b+','+a,all=new Map,inside={},outer={},dimer={},deg=Array(L*L).fill(0),type=i=>2*(Math.floor(i/L)%2)+i%2;
function set(a,b,kind,T){let k=key(a,b);assert(!all.has(k),'alias');all.set(k,kind);let u=[type(a),type(b)].sort().join(',');T[u]=(T[u]||0)+1;if(kind==='d')deg[a]++,deg[b]++}
for(let x=0;x<m;x++)for(let y=0;y<m;y++){let a=id(2*x,2*y),b=id(2*x,2*y+1),c=id(2*x+1,2*y),d=id(2*x+1,2*y+1);for(let [u,w]of [[a,b],[a,c],[b,d],[c,d]])set(u,w,'i',inside);for(let [u,w]of [[b,id(2*x,2*y+2)],[d,id(2*x+1,2*y+2)],[c,id(2*x+2,2*y)],[d,id(2*x+2,2*y+1)]])set(u,w,'o',outer);set(b,id(2*x+1,2*y+2),'d',dimer);set(id(2*x+2,2*y),d,'d',dimer)}
assert(deg.every(x=>x===1),'dimer');assert(all.size===5*L*L/2,'total');for(let T of [inside,outer,dimer])assert(Object.values(T).every(x=>x===m*m),'same type counts');geo.push({L,inside,outer,dimer,total:all.size});}
return{out,ranks,qnorm,cov,geo}}
