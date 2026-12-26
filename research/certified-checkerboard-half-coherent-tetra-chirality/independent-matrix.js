function audit(R){
const assert=(b,m)=>{if(!b)throw Error(m||"assert")},pop=s=>s.toString(2).replace(/0/g,"").length;
const xy={single:[[0,0]],pair:[[0,0],[1,1]],straight:[[0,0],[1,1],[-1,-1]],bent:[[0,0],[1,1],[-1,1]]};
const dirs=[[1,1],[-1,1],[-1,-1],[1,-1]],vs=[[0,0],[1,0],[1,1],[0,1]];
let geos=[];for(let L of [4,6,8,12,16])for(let [name,centers] of Object.entries(xy)){
let mod=x=>(x%L+L)%L, id=(x,y)=>mod(x)+L*mod(y), count=new Map, E=new Map, patchN=0, key=(a,b)=>[a,b].sort((a,b)=>a-b).join(","), inc=(m,k)=>m.set(k,(m.get(k)||0)+1);
let rotations=name==="single"?1:name==="straight"?2:4;
for(let x=0;x<L;x++)for(let y=0;y<L;y++)if((x+y)%2===0)for(let k=0;k<rotations;k++){
let union=new Set;for(let [dx,dy] of centers){for(let j=0;j<k;j++)[dx,dy]=[-dy,dx];let X=mod(x+dx),Y=mod(y+dy);assert((X+Y)%2===0);assert((X%2===x%2)===(dx===0&&dy===0));inc(count,id(X,Y));let v=vs.map(([u,w])=>id(X+u,Y+w));v.forEach(i=>union.add(i));for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)inc(E,key(v[a],v[b]));}
assert(union.size===1+3*centers.length);patchN++;}
let cov=rotations*centers.length;assert(count.size===L*L/2&&E.size===3*L*L&&[...count.values(),...E.values()].every(x=>x===cov));geos.push({shape:name,L,N:L*L,tetra:count.size,bonds:E.size,patches:patchN,coverage:cov});
}
assert(JSON.stringify(geos)===JSON.stringify(R.geometry.out));
const pairs=[[0,1,2,1],[0,2,1,-1],[1,0,2,-1],[1,2,0,1],[2,0,1,1],[2,1,0,-1]];
function build(name,sg,full=false){
let coords=[],tets=xy[name].map(([x,y])=>vs.map(([a,b])=>{let k=[x+a,y+b].join(",");if(!coords.includes(k))coords.push(k);return coords.indexOf(k)}));let n=coords.length,m=tets.length,states=Array.from({length:1<<n},(_,i)=>(1<<n)-1-i).filter(s=>full||pop(s)===Math.floor(n/2)),d=states.length,idx=new Map(states.map((s,i)=>[s,i])),zero=()=>Array.from({length:d},()=>Array(d).fill(0n)),H=zero(),B=zero(),C=zero();
const gram=A=>{let Q=zero();for(let row of A){let nz=row.map((v,i)=>[v,i]).filter(([v])=>v);for(let [v,i] of nz)for(let [w,j] of nz)Q[i][j]+=v*w}return Q};
for(let [j,tet] of tets.entries()){let A=zero();
for(let [k,s] of states.entries()){
for(let a=0;a<4;a++)for(let b=a+1;b<4;b++){let u=tet[a],v=tet[b],diff=((s>>u)^(s>>v))&1;H[k][k]+=diff?-1n:1n;if(diff)H[idx.get(s^(1<<u)^(1<<v))][k]+=2n;
for(let c=b+1;c<4;c++){let sites=[u,v,tet[c]];for(let [x,y,z,w] of pairs){let t=s,coef=w;for(let [i,col] of [x,y,z].entries()){let p=sites[i],bit=(s>>p)&1;if(col!==2)t^=1<<p;if(col!==0&&bit)coef=-coef;}if(idx.has(t))A[idx.get(t)][k]+=BigInt(coef);}}}}
for(let i=0;i<d;i++)for(let k=0;k<d;k++){assert(A[i][k]%2n===0n);A[i][k]/=2n;B[i][k]+=BigInt(j?sg:1)*A[i][k];}
for(let i=0;i<d;i++)for(let k=0;k<d;k++)assert(A[i][k]===-A[k][i]);
let G=gram(A);for(let i=0;i<d;i++)for(let k=0;k<d;k++)C[i][k]+=BigInt(m)*G[i][k];
}
return {name,n,m,d,states,idx,coords,H,Q:gram(B),C,B};
}
function blocks(M,s){let {d,n,coords,states,idx,name}=s;if(n!==10)return [M];let perm=coords.map(k=>{let [x,y]=k.split(",").map(Number);return coords.indexOf([1-x,name==="straight"?1-y:y].join(","))});assert(perm.every(x=>x>=0));let P=states.map(b=>idx.get(perm.reduce((a,j,i)=>a|(((b>>i)&1)<<j),0))),F=states.map(b=>idx.get(b^((1<<n)-1)));
for(let i=0;i<d;i++)for(let j=0;j<d;j++)assert(M[i][j]===M[P[i]][P[j]]&&M[i][j]===M[F[i]][F[j]]);
let out=[];for(let a of [1n,-1n])for(let b of [1n,-1n]){let used=new Set(),V=[];for(let i=0;i<d;i++){if(used.has(i))continue;let w=new Map;for(let [j,v] of [[i,1n],[P[i],a],[F[i],b],[P[F[i]],a*b]]){used.add(j);w.set(j,(w.get(j)||0n)+v)}let u=[...w].filter(x=>x[1]);if(u.length){let g=u[0][1];V.push(u.map(([j,v])=>[j,v/g]));}}
out.push(V.map(u=>V.map(v=>u.reduce((z,[i,x])=>z+v.reduce((r,[j,y])=>r+x*y*M[i][j],0n),0n))));}assert(out.reduce((a,b)=>a+b.length,0)===252);return out;}
function det(M){let A=M.map(r=>r.slice()),d=A.length,p=1n;for(let k=0;k<d;k++){let q=A[k][k];assert(q>0n,"pivot "+k);for(let i=k+1;i<d;i++)for(let j=k+1;j<d;j++){let z=q*A[i][j]-A[i][k]*A[k][j];assert(z%p===0n);A[i][j]=z/p}p=q}return p;}
let checks=[];function check(s,mode,a,l){let {H,Q,C,m,d}=s;let D=1000000n*256n*BigInt(m*m);let M=H.map((r,i)=>r.map((v,j)=>mode==="geo"?-Q[i][j]*1000000n+(i===j?BigInt(l)*D/1000000n:0n):v*D/(8n*BigInt(m))+BigInt(a)*(mode==="local"?C[i][j]:-Q[i][j])*1000000n-(i===j?BigInt(l)*D/1000000n:0n)));let b=blocks(M,s);checks.push({shape:s.name,mode,a,l,dimensions:b.map(x=>x.length),detDigits:b.map(x=>det(x).toString().length)});}
for(let r of R.arithmetic.macro){let s=build(r.shape,r.sg);check(s,"geo",0,r.geometry);check(s,"macro",8,r.l);let v=r.geometryRay.v.slice().reverse().map(BigInt),num=v.reduce((a,x,i)=>a+x*s.Q[i].reduce((b,y,j)=>b+y*v[j],0n),0n),den=256n*BigInt(s.m*s.m)*v.reduce((a,x)=>a+x*x,0n);assert(num===BigInt(r.geometryRay.num)&&den===BigInt(r.geometryRay.den));}
for(let r of R.arithmetic.local)check(build(r.shape,1),"local",r.a,r.l);
let s=build("single",1,true),Q=s.Q;assert(Q.reduce((a,r,i)=>a+r[i],0n)===96n);for(let i=0;i<16;i++)for(let j=0;j<16;j++){assert(Q[i].reduce((a,v,k)=>a+v*Q[k][j],0n)===16n*Q[i][j]);assert(s.H[i].reduce((a,v,k)=>a+v*Q[k][j],0n)===-2n*Q[i][j]);}return {geos,checks,blockCount:checks.reduce((a,b)=>a+b.dimensions.length,0),rank:6};
}
