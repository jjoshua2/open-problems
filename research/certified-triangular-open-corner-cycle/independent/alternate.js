function audit(rows,falls){
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let g=gcd(a,b);return[a/g,b/g]},p=x=>Q(...x),add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],eq=(a,b)=>cmp(a,b)===0n,fmt=a=>a.map(String),assert=(x,m)=>{if(!x)throw Error(m)};
function mat(n,f){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(f(i,j))))}
const sw=(n,a,b)=>mat(2**n,(i,j)=>{let d=(j>>a&1)^(j>>b&1);return i===(j^(d<<a)^(d<<b))?1:0}),I=n=>mat(n,(i,j)=>i===j?1:0),A=(a,b)=>a.map((r,i)=>r.map((v,j)=>v+b[i][j])),S=(a,k)=>a.map(r=>r.map(v=>v*BigInt(k))),M=(a,b)=>a.map(r=>b[0].map((_,j)=>r.reduce((s,x,i)=>s+x*b[i][j],0n))),C=(a,b)=>A(M(a,b),S(M(b,a),-1)),same=(a,b)=>a.every((r,i)=>r.every((v,j)=>v===b[i][j]));
let P=sw(3,0,1),B=A(S(P,2),S(I(8),-1)),H=A(S(sw(3,0,2),2),S(I(8),-1));assert(same(M(B,B),A(S(I(8),3),S(B,-2))),"spin polynomial");
 // B=4b, H=4h: [B,[H,B]]=64*[b,[h,b]]=32*(P H_phys P−H_phys)=8*(P H P−H).
assert(same(C(B,C(H,B)),S(A(M(M(P,H),P),S(H,-1)),8)),"swap double commutator");
function gain(v,wc,e){return div(sub(mul(mul(Q(2),e),v),mul(mul(e,e),wc)),add(Q(1),mul(mul(e,e),v)))}
let dc3=gain(Q(9,16),Q(27,8),Q(1,6)),dc2=gain(Q(3,8),Q(33,16),Q(2,11)),fb=gain(Q(3,16),Q(33,32),Q(2,11));assert(eq(dc3,Q(6,65))&&eq(dc2,Q(33,490))&&eq(fb,Q(33,974)),"filter arithmetic");
let out=[];
for(let [ix,r]of rows.entries()){let {n,k,L}=r;assert(L===n*k,"tiling length");
 // Source orientation diagonal +,+; build undirected adjacency from full six displacements.
 let adj=Array.from({length:L*L},()=>new Set),mod=(x,m)=>(x%m+m)%m,idx=(x,y)=>mod(x,L)*L+mod(y,L);
 for(let x=0;x<L;x++)for(let y=0;y<L;y++){let a=idx(x,y);for(let [dx,dy]of [[1,0],[-1,0],[0,1],[0,-1],[1,1],[-1,-1]])adj[a].add(idx(x+dx,y+dy));assert(adj[a].size===6,"periodic degree")}
 // Literal reflection about coordinate centre preserves tile boundaries.
 function label(i){let x=Math.floor(i/L),y=L-1-i%L;let a=Math.floor(x/n),b=Math.floor(y/n);return {t:a*k+b,group:mod(a+b,k),p:[x%n,y%n]}}
 const corner=p=>(p[0]===n-1&&p[1]===0)||(p[0]===0&&p[1]===n-1),key=(a,b)=>[a.t+":"+a.p.join(","),b.t+":"+b.p.join(",")].sort().join("|");
 let int=0,ext=0,seam=new Set,internalCorners=new Map,degree=new Map,groups=Array.from({length:k},()=>new Set),perTile=Array(k*k).fill(0);
 for(let a=0;a<adj.length;a++){let u=label(a);groups[u.group].add(u.t);for(let b of adj[a]){if(a>=b)continue;let v=label(b);if(u.t===v.t){int++;perTile[u.t]++;assert(!(corner(u.p)&&corner(v.p)),"both corners internal edge");for(let s of [u,v])if(corner(s.p)){let h=s.t+":"+s.p.join(",");internalCorners.set(h,(internalCorners.get(h)||0)+1)}}else{ext++;if(u.group===v.group){assert(corner(u.p)&&corner(v.p)&&u.p[0]+v.p[0]===n-1&&u.p[1]+v.p[1]===n-1,"same group only corner");seam.add(key(u,v));for(let s of [u,v]){let h=s.t+":"+s.p.join(",");degree.set(h,(degree.get(h)||0)+1)}}}}}
 assert(int+ext===3*L*L&&perTile.every(x=>x===2*n*(n-1)+(n-1)**2)&&int===k*k*(2*n*(n-1)+(n-1)**2),"full edge counts");
 assert(internalCorners.size===2*k*k&&[...internalCorners.values()].every(x=>x===3)&&degree.size===2*k*k&&[...degree.values()].every(x=>x===1),"all opposite corners degree/disjoint");
 assert(seam.size===k*k&&groups.every(x=>x.size===k),"cycle count");
 let expected=new Set(r.E.flat().map(e=>key({t:e.a,p:e.p},{t:e.b,p:e.q})));assert(expected.size===seam.size&&[...seam].every(x=>expected.has(x)),"author seams");
 const delta=k===2?dc2:dc3,old=Q(-2842203,5000000),Lnew=add(old,div(delta,Q(k*n*n))),raw=mul(Lnew,Q(4*n*n));assert(eq(Lnew,p(r.lower)),"site lower");
 let f=falls[ix];for(let node of f.pairs){let E=node.edges.map(([a,b])=>key({t:node.a,p:a},{t:node.b,p:b}));assert(E.length===(k===2?2:1)&&E.every(x=>seam.has(x)),"fallback edge")}
 let fall=add(old,div(mul(fb,Q(f.pairs.length)),Q(k*k*n*n)));assert(eq(fall,p(f.lower))&&cmp(Lnew,fall)>0n,"fallback lower");
 assert(r.qualified===(n!==16),"offlist");
 out.push({n,k,L,internal:int,intertile:ext,intragroup:seam.size,intergroup:ext-seam.size,eachTile:perTile[0],group:groups.map(x=>[...x].sort((a,b)=>a-b)),delta:fmt(delta),site:fmt(Lnew),raw:fmt(raw),fallback:fmt(fall),qualified:r.qualified})
}return {rows:out,controls:{B4Polynomial:true,swapDoubleCommutator:true,offlist1024:false}}}

if(typeof require!=='undefined'&&require.main===module){let fs=require('fs'),j=i=>JSON.parse(fs.readFileSync(process.argv[i],'utf8'));console.log(JSON.stringify(audit(j(2),j(3)),null,2))}
