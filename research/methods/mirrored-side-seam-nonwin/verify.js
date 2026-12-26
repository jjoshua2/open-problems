// Exact rational side-seam transfer, no optimization assumptions.
// All adopted epsilon values are rational. Maximum candidate for the
// proven budget only, not upper bound on unknown true cluster method.
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function f(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}let g=gcd(a,b);return[a/g,b/g]}
const add=(a,b)=>f(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>f(a[0]*b[0],a[1]*b[1]),div=(a,b)=>f(a[0]*b[1],a[1]*b[0]),neg=a=>[-a[0],a[1]],gt=(a,b)=>a[0]*b[1]>b[0]*a[1],str=a=>a.join("/");
const cfg=[[8,4,"-312745059651/500000000000","-16875532787/25000000000"],[12,2,"-642182010487/1000000000000","-3368072015/5000000000"],[16,2,"-162614973977/250000000000","-16875532787/25000000000"]];
function rat(s){return f(...s.split("/"))}
let rows=[];
for(let [n,k,oldS,donorS] of cfg){let L=n*k, edge=new Set(),groups=new Map(),pairs=new Map(),selected=new Set(),seam=new Set(),m=0;const group=(x,y)=>Math.floor(y/n)*k/2+Math.floor(x/n/2);
const id=(x,y)=>y*L+x; const key=(a,b)=>a<b?`${a},${b}`:`${b},${a}`;const tile=(x,y)=>Math.floor(y/n)*k+Math.floor(x/n);
for(let y=0;y<L;y++)for(let x=0;x<L;x++)for(let [dx,dy] of [[1,0],[0,1]]){let u=(x+dx)%L,v=(y+dy)%L,e=key(id(x,y),id(u,v));if(edge.has(e))throw Error("duplicate");edge.add(e);if(tile(x,y)!==tile(u,v)&&group(x,y)===group(u,v)){if(dy)throw Error("vertical same group");seam.add(e);if(y%2===0){selected.add(e);let g=group(x,y);groups.set(g,(groups.get(g)||0)+1)}}}
if(edge.size!==2*L*L||groups.size!==k*k/2)throw Error("geometry");m=[...groups.values()][0];if([...groups.values()].some(v=>v!==m))throw Error("uneven");let endpoints=new Set;for(let e of selected){for(let a of e.split(",").map(Number)){if(endpoints.has(a))throw Error("overlap");endpoints.add(a)}}for(let e of edge){let [a,b]=e.split(",").map(Number),x=a%L,y=a/L|0,u=b%L,v=b/L|0;if(tile(x,y)===tile(u,v)&&endpoints.has(a)&&endpoints.has(b))throw Error("cross internal support")}
let v=f(3*m,16),W=f(9*m,8),best=f(0),be=f(0);
for(let a=1;a<=2000;a++){let e=f(a,12000),gain=div(add(mul(f(2),mul(e,v)),neg(mul(mul(e,e),W))),add(f(1),mul(mul(e,e),v)));if(gt(gain,best)){best=gain;be=e}}
let old=rat(oldS),donor=rat(donorS),bound=add(donor,div(best,f(2*n*n)));
rows.push({n,k,m,edges:edge.size,seams:seam.size,selected:selected.size,epsilon:str(be),delta:str(best),lower:str(bound),old:oldS,donor:donorS,strict:gt(bound,old)});
}
return rows;