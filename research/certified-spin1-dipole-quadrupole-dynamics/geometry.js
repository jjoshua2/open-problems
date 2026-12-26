function geometry(){
const assert=(x,m)=>{if(!x)throw Error(m)};
function audit(N,T,match,part,tag,L){let deg=Array(N).fill(0),cover=Array(N).fill(0),edges=new Set;for(let t of T){assert(new Set(t).size===4,"tetra distinct");for(let i of t)cover[i]++;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){let a=Math.min(t[i],t[j]),b=Math.max(t[i],t[j]),key=a+","+b;assert(!edges.has(key),"edge duplicate");edges.add(key);deg[a]++;deg[b]++}}assert(T.length===N/2&&edges.size===3*N&&deg.every(i=>i===6)&&cover.every(i=>i===2),"tetra cover");let occ=Array(N).fill(0);for(let[x,y]of match){let a=Math.min(x,y),b=Math.max(x,y);assert(edges.has(a+","+b),"matching physical");occ[x]++;occ[y]++}assert(occ.every(x=>x===1),"perfect matching");
if(part){let c=Array(N).fill(0);for(let t of part)for(let i of t)c[i]++;assert(c.every(x=>x===1),"tetra partition")}
return {tag,L,N,tetra:T.length,edges:edges.size,matching:match.length,tetra_partition:part?part.length:null,outer_count_max:18};
}
let out=[];for(let L of [4,6,8]){
const mod=x=>(x%L+L)%L,cell=(x,y,z)=>((mod(x)*L+mod(y))*L+mod(z)),off=[[0,0,0],[1,0,0],[0,1,0],[0,0,1]],T=[],A=[],M=[];
for(let x=0;x<L;x++)for(let y=0;y<L;y++)for(let z=0;z<L;z++){let a=off.map((_,k)=>4*cell(x,y,z)+k),b=off.map(([dx,dy,dz],k)=>4*cell(x-dx,y-dy,z-dz)+k);T.push(a,b);A.push(a);M.push([a[0],a[1]],[a[2],a[3]])}out.push(audit(4*L**3,T,M,A,"pyrochlore",L));
let C=[],CP=[],CM=[],idx=(x,y)=>mod(x)*L+mod(y);for(let x=0;x<L;x++)for(let y=0;y<L;y++)if((x+y)%2===0){let t=[idx(x,y),idx(x+1,y),idx(x,y+1),idx(x+1,y+1)];C.push(t);if(x%2===0){CP.push(t);CM.push([t[0],t[1]],[t[2],t[3]])}}out.push(audit(L*L,C,CM,CP,"checkerboard",L));
let D=[[1,0],[0,1],[-1,1],[-1,0],[0,-1],[1,-1]],V=(x,y,k)=>6*idx(x,y)+(k%6+6)%6,R=[],RM=[];for(let x=0;x<L;x++)for(let y=0;y<L;y++){for(let j=0;j<3;j++){let [dx,dy]=D[j];R.push([V(x,y,j),V(x,y,j+1),V(x+dx,y+dy,j+3),V(x+dx,y+dy,j+4)])}for(let j=0;j<6;j+=2)RM.push([V(x,y,j),V(x,y,j+1)])}out.push(audit(6*L*L,R,RM,null,"crossedruby",L))
}
// one common center and antisymmetric spin1 outer triple (all m=-1,0,1) exact each central m; H=-3 and sum swap=-2, hence A=0. Product of two such outer triplets saturates both hourglass tetra simultaneously.
const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]],sign=a=>{let s=1;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)if(a[i]>a[j])s=-s;return s},mask=a=>a.reduce((s,m,i)=>s+m*3**i,0),vec=b=>Array.from({length:4},(_,i)=>Math.floor(b/3**i)%3);let checks=0;
for(let center=0;center<3;center++){let v=new Map(perms.map(a=>[mask([center,...a]),sign(a)])),H=new Map,S=new Map;const acc=(M,k,x)=>M.set(k,(M.get(k)||0)+x);for(let[b,x]of v){let a=vec(b);for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){acc(H,b,x*(a[i]-1)*(a[j]-1));for(let d of [-1,1]){let c=a.slice();c[i]+=d;c[j]-=d;if(c.every(m=>m>=0&&m<=2))acc(H,mask(c),x)}let w=a.slice();[w[i],w[j]]=[w[j],w[i]];acc(S,mask(w),x)}}for(let b=0;b<81;b++){assert((H.get(b)||0)===-3*(v.get(b)||0)&&(S.get(b)||0)===-2*(v.get(b)||0),"outer triple saturator");checks++}}
return{out,saturator_checks:checks,single_tetra_all_lambda_obstruction:"H=-3,A=0",paired_tetra_all_lambda_obstruction:"common central spin times two antisymmetric triples, H=-6,A=0"};
}
if(typeof require!=="undefined"&&require.main===module)console.log(JSON.stringify(geometry(),null,2))
