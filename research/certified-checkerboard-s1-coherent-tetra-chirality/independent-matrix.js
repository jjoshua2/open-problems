function audit(R){const assert=(b,m)=>{if(!b)throw Error(m||"assert")};const xy={single:[[0,0]],pair:[[0,0],[1,1]]};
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

const eps=[[0,1,2,1],[0,2,1,-1],[1,0,2,-1],[1,2,0,1],[2,0,1,1],[2,1,0,-1]];
const zero=d=>Array.from({length:d},()=>Array(d).fill(0n)),eye=d=>zero(d).map((r,i)=>r.map((v,j)=>i===j?1n:0n)),scale=(A,k)=>A.map(r=>r.map(v=>v*k)),add=(A,B)=>A.map((r,i)=>r.map((v,j)=>v+B[i][j])),shift=(A,k)=>add(A,scale(eye(A.length),k)),eq=(A,B)=>A.every((r,i)=>r.every((v,j)=>v===B[i][j])),tr=A=>A.reduce((a,r,i)=>a+r[i],0n);
function mul(A,B){let C=zero(A.length);for(let i=0;i<A.length;i++)for(let k=0;k<A.length;k++)if(A[i][k])for(let j=0;j<A.length;j++)if(B[k][j])C[i][j]+=A[i][k]*B[k][j];return C;}
function gram(A){return mul(A.map((r,i)=>r.map((v,j)=>A[j][i])),A)}
let S;
function build(name,sg,full=false){
let coords=[],tets=xy[name].map(([x,y])=>vs.map(([a,b])=>{let k=[x+a,y+b].join(",");if(!coords.includes(k))coords.push(k);return coords.indexOf(k)})),n=coords.length,m=tets.length,p=Array.from({length:n},(_,i)=>3**i),digit=(s,i)=>Math.floor(s/p[i])%3-1;
let states=Array.from({length:3**n},(_,i)=>3**n-1-i).filter(s=>full||p.reduce((a,_,i)=>a+digit(s,i),0)===0),idx=new Map(states.map((s,i)=>[s,i])),d=states.length,H=zero(d),B=zero(d),C=zero(d),D=zero(d);
function axis(s,i,c){let a=digit(s,i);if(c===2)return a?[[s,a]]:[];let r=[];if(a>-1)r.push([s-p[i],1]);if(a<1)r.push([s+p[i],c===1?-1:1]);return r}
for(let [j,t] of tets.entries()){
let A=zero(d);for(let [k,s] of states.entries()){
for(let a=0;a<4;a++)for(let b=a+1;b<4;b++){
let u=t[a],v=t[b],x=digit(s,u),y=digit(s,v);H[k][k]+=BigInt(x*y);if(x>-1&&y<1)H[idx.get(s-p[u]+p[v])][k]++;if(x<1&&y>-1)H[idx.get(s+p[u]-p[v])][k]++;
for(let c=b+1;c<4;c++)for(let [i1,i2,i3,w] of eps)for(let [s1,z1] of axis(s,u,i1))for(let [s2,z2] of axis(s1,v,i2))for(let [s3,z3] of axis(s2,t[c],i3))if(idx.has(s3))A[idx.get(s3)][k]+=BigInt(w*z1*z2*z3);
}
if(S){let q=t.reduce((a,v,i)=>a+(digit(s,v)+1)*3**i,0);for(let u=0;u<81;u++){let val=S[80-u][80-q];if(val){let r=s+t.reduce((a,v,i)=>a+(Math.floor(u/3**i)%3-Math.floor(q/3**i)%3)*p[v],0);assert(idx.has(r));D[idx.get(r)][k]+=val;}}}
}
A=A.map(r=>r.map(v=>{assert(v%2n===0n);return v/2n}));assert(A.every((r,i)=>r.every((v,j)=>v===-A[j][i])));B=add(B,scale(A,BigInt(j?sg:1)));C=add(C,scale(gram(A),BigInt(m)));
}
return {name,n,m,d,states,idx,coords,H,Q:gram(B),C,D,p};
}
let loc=build("single",1,true),Q=loc.Q,H=loc.H,E=[-4n,-3n,-1n,2n,6n],I=eye(81),Z=zero(81),char=E.reduce((A,e)=>mul(A,shift(H,-e)),I);assert(eq(char,Z)&&eq(mul(H,Q),mul(Q,H)));
let pol=add(shift(mul(Q,Q),16n),scale(Q,-12n)),G=[4n,16n,24n].reduce((A,e)=>mul(A,shift(Q,-e)),pol);S=shift(G,24576n);assert(eq(mul(S,S),scale(S,24576n))&&eq(mul(S,Q),scale(Q,24576n))&&tr(S)===46n*24576n);
let moments=[];for(let [j,e] of E.entries()){let P=I,den=1n;for(let v of E)if(v!==e){P=mul(P,shift(H,-v));den*=e-v}assert(eq(mul(P,P),scale(P,den)));let annih=j===1?mul(Q,pol):j===2?mul(mul(Q,shift(Q,-4n)),shift(Q,-24n)):j===3?mul(Q,shift(Q,-16n)):Q;assert(eq(mul(P,annih),Z));moments.push([tr(P),tr(mul(P,Q)),tr(mul(P,mul(Q,Q)))].map(v=>{assert(v%den===0n);return String(v/den)}));}assert(JSON.stringify(moments)===JSON.stringify(R.arithmetic.spectrum.sectors.map(r=>r.moments)));
function blocks(M,s){let {d,n,coords,states,idx,p,name}=s;let perm=coords.map(k=>{let [x,y]=k.split(",").map(Number);return coords.indexOf([2-x,2-y].join(","))});let P=name==="single"?states.map((_,i)=>i):states.map(b=>idx.get(perm.reduce((a,j,i)=>a+(Math.floor(b/p[i])%3)*p[j],0))),F=states.map(b=>idx.get(3**n-1-b));for(let i=0;i<d;i++)for(let j=0;j<d;j++)assert(M[i][j]===M[P[i]][P[j]]&&M[i][j]===M[F[i]][F[j]]);
let out=[];for(let a of name==="single"?[1n]:[1n,-1n])for(let b of [1n,-1n]){let used=new Set(),V=[];for(let i=0;i<d;i++){if(used.has(i))continue;let w=new Map;for(let [j,v] of [[i,1n],[P[i],a],[F[i],b],[P[F[i]],a*b]]){used.add(j);w.set(j,(w.get(j)||0n)+v)}let u=[...w].filter(x=>x[1]);if(u.length){let g=u[0][1];V.push(u.map(([j,v])=>[j,v/g]));}}out.push(V.map(u=>V.map(v=>u.reduce((z,[i,x])=>z+v.reduce((r,[j,y])=>r+x*y*M[i][j],0n),0n))));}assert(out.reduce((a,b)=>a+b.length,0)===d);return out;}
function det(M){let A=M.map(r=>r.slice()),d=A.length,p=1n;for(let k=0;k<d;k++){let q=A[k][k];assert(q>0n,"pivot "+k);for(let i=k+1;i<d;i++)for(let j=k+1;j<d;j++){let z=q*A[i][j]-A[i][k]*A[k][j];assert(z%p===0n);A[i][j]=z/p}p=q}return p;}

let checks=[];function check(s,mode,a,l){let {m,H,Q,C,D}=s,den=mode==="support"?24576n*BigInt(m):16n*BigInt(m*m),K=1000000n*den*BigInt(2*m),X=mode==="support"?D:mode==="square"?C:Q,M=H.map((r,i)=>r.map((v,j)=>mode==="geo"?-X[i][j]*K/den+(i===j?BigInt(l)*K/1000000n:0n):v*K/BigInt(2*m)+BigInt(a)*(mode==="macro"?-X[i][j]:X[i][j])*K/den-(i===j?BigInt(l)*K/1000000n:0n)));let b=blocks(M,s);checks.push({name:s.name,mode,a,l,dimensions:b.map(x=>x.length),detDigits:b.map(x=>det(x).toString().length)});}
for(let r of R.arithmetic.macro){let s=build(r.name,r.sg);check(s,"geo",0,r.geometry);check(s,"macro",1,r.l);let v=r.geometryRay.v.slice().reverse().map(BigInt),num=v.reduce((a,x,i)=>a+x*s.Q[i].reduce((b,y,j)=>b+y*v[j],0n),0n),den=16n*BigInt(s.m*s.m)*v.reduce((a,x)=>a+x*x,0n);assert(num===BigInt(r.geometryRay.num)&&den===BigInt(r.geometryRay.den));}
let pair=build("pair",1);for(let r of R.arithmetic.locals)check(pair,r.name,r.a,r.l);let rejected=false;try{check(pair,"square",300,-1514000)}catch(e){rejected=true}assert(rejected);return {geos,moments,rank:46,checks,blockCount:checks.reduce((a,b)=>a+b.dimensions.length,0),rejected};
}
