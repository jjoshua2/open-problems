function edgeCheck(p,b){
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,R=(a,b=1n)=>{if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},parse=s=>R(...s.split("/").map(BigInt)),A=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),S=(a,b)=>A(a,[-b[0],b[1]]),M=(a,b)=>R(a[0]*b[0],a[1]*b[1]),D=(a,b)=>R(a[0]*b[1],a[1]*b[0]),eq=(a,b)=>a[0]*b[1]===a[1]*b[0],abs=a=>[a[0]<0n?-a[0]:a[0],a[1]],w=b.weights.map(parse),d=p.D.map(r=>r.map(parse)),g=p.G.map(parse),sh=Array.from({length:228},()=>R(0n)),gamma=parse(b.gamma);
let edges=0,bToB=0;for(let i=0;i<228;i++)for(let j=i+1;j<228;j++)if(j>=196&&d[i][j][0]){
if(!eq(d[i][j],d[j][i])||w[i][0]<=0n||w[j][0]<=0n)throw Error("edge symmetry/positive");
let s=D(M(abs(d[i][j]),w[j]),w[i]),t=D(M(abs(d[i][j]),w[i]),w[j]);if(s[0]<=0n||t[0]<=0n||!eq(M(s,t),M(d[i][j],d[i][j])))throw Error("rank-one");sh[i]=A(sh[i],s);sh[j]=A(sh[j],t);edges++;if(i>=196){bToB++;if(p.pairs[i][0]!==p.pairs[j][1]||p.pairs[i][1]!==p.pairs[j][0])throw Error("B non swap")}}
if(!sh.every((a,i)=>eq(a,parse(b.shifts[i]))))throw Error("shift mismatch");
for(let i=196;i<228;i++){let v=A(sh[i],d[i][i]);if(!eq(v,D(g[i],gamma))||!eq(v,parse(b.Bdiag[i-196].Dhat)))throw Error("balanced diagonal")}
let alloc=[];for(let a=0;a<=2;a++)for(let b=0;b<=1;b++)for(let c=0;c<=2-a;c++)for(let e=0;e<=1-b;e++)alloc.push([a,b,c,e,2-a-c,1-b-e]);return {edges,bToB,balanced:32,shifts:sh.map(x=>x.join("/")),alloc,groupCount:new Set(alloc.map(([a,b,c,e])=>[a,b,c+e].join(","))).size,allocations:alloc.length};
}