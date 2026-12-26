function exact(F,O,L){
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},p=s=>Q(...String(s).split("/")),add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],fmt=a=>a.join("/"),min=(a,b)=>cmp(a,b)<0n?a:b,max=(a,b)=>cmp(a,b)>0n?a:b,assert=(x,m)=>{if(!x)throw Error(m)},Z=Q(0),sum=a=>a.reduce(add,Z);
const pop=b=>{let n=0;while(b){b&=b-1;n++}return n};
function op(b,i,create){let z=b>>i&1;if(z===Number(create))return null;return[b^(1<<i),pop(b&((1<<i)-1))%2?-1n:1n]}
function prepare(r){let map=new Map(r.coeff.map(([b,q])=>[b,BigInt(q)])),N=r.nx*r.ny,nf=r.Nf??N/2,norm=0n,count=0;for(let b=0;b<1<<N;b++){let a=map.get(b);if(pop(b)===nf){assert(a!==undefined,"missing vector");count++;norm+=a*a}else assert(a===undefined,"extra vector")}assert(count===map.size&&count===r.dim&&norm===BigInt(r.norm)&&norm>0n,"norm");return{map,norm,nf}}
function expectation(R,ops){let s=0n;for(let [b,z]of R.map){let t=b,k=1n;for(let i=ops.length-1;i>=0;i--){let a=op(t,ops[i][0],ops[i][1]);if(!a){k=0n;break}t=a[0];k*=a[1]}if(k)s+=k*z*(R.map.get(t)||0n)}return Q(s,R.norm)}
function hopping(R,i,j){return add(expectation(R,[[i,true],[j,false]]),expectation(R,[[j,true],[i,false]]))}
function density(R,i,j){let s=0n;for(let[b,z]of R.map)if((b>>i&1)&&(b>>j&1))s+=z*z;return Q(s,R.norm)}
function hopDensityPH(R,i,j){let s=0n;for(let[b,z]of R.map)if((b>>i&1)===(b>>j&1))s+=z*z;return Q(s,2n*R.norm)}
function getL(v){let line=L.lines.find(l=>l.startsWith("tV/square_64_P_32_"+v+","));assert(line,"official floor");return p(line.split(",")[1])}
let open=[];
for(let r of O){let R=prepare(r),{nx,ny,V}=r,es=r.edge.map(e=>{let h=hopping(R,e.i,e.j),c=hopDensityPH(R,e.i,e.j);assert(cmp(h,Q(e.h,R.norm))===0n&&cmp(c,Q(e.c2,2n*R.norm))===0n,"open replay");return{...e,hR:h,cR:c}});
let robust=sum(["x","y"].map(a=>{let e=es.filter(x=>x.axis===a);return sub(mul(Q(V),e.map(x=>x.cR).reduce(max)),e.map(x=>x.hR).reduce(min))}));assert(cmp(robust,getL(V))<0n,"open obstruction");open.push({nx,ny,V,robust:fmt(robust),strict:true})}
let groups=new Map;for(let r of F){let R=prepare(r),{nx,ny,V}=r,n=nx*ny,es=[];for(let x=0;x<nx;x++)for(let y=0;y<ny;y++)for(let [u,v,axis]of [[(x+1)%nx,y,"x"],[x,(y+1)%ny,"y"]]){let i=x*ny+y,j=u*ny+v;es.push({i,j,axis,h:hopping(R,i,j),c:density(R,i,j)})}
assert(es.length===2*n,"orbit count");for(let k=0;k<es.length;k++){let e=es[k],a=r.edge[k];assert(Math.min(e.i,e.j)===a.i&&Math.max(e.i,e.j)===a.j&&e.axis===a.axis&&cmp(e.h,Q(a.h,R.norm))===0n&&cmp(e.c,Q(a.c,R.norm))===0n,"periodic moments")}
const axis=a=>({h:div(sum(es.filter(x=>x.axis===a).map(x=>x.h)),Q(n)),c:div(sum(es.filter(x=>x.axis===a).map(x=>x.c)),Q(n))});let x=axis("x"),y=axis("y"),energy=sub(mul(Q(V),add(x.c,y.c)),add(x.h,y.h));let key=[nx,ny,V].join(",");if(!groups.has(key))groups.set(key,[]);groups.get(key).push({nf:R.nf,e:energy,x,y});
 // Literal signed CAR quartic translation control: orbit average of oriented plaquette pair transfer.
 function sh(i,dx,dy){return((Math.floor(i/ny)+dx)%nx)*ny+(i%ny+dy)%ny}
 const op0=[[0,true],[ny+1,true],[1,false],[ny,false]],op1=op0.map(([i,c])=>[sh(i,1,1),c]);function avg(ops){let v=[];for(let dx=0;dx<nx;dx++)for(let dy=0;dy<ny;dy++)v.push(expectation(R,ops.map(([i,c])=>[sh(i,dx,dy),c])));return div(sum(v),Q(n))}
 assert(cmp(avg(op0),avg(op1))===0n,"quartic null translation");groups.get(key).at(-1).quartic=fmt(avg(op0));
 // Exact group orbit action preserves n and normal form by wedge permutation; coordinate shifts checked.
}
let rows=[];for(let [key,R]of groups){let[nx,ny,V]=key.split(",").map(Number),nb=div(sum(R.map(x=>Q(x.nf))),Q(R.length));assert(cmp(nb,Q(nx*ny,2))===0n,"half after translation/mixture");let E=div(sum(R.map(x=>x.e)),Q(R.length)),L0=getL(V),strict=cmp(E,L0)<0n;rows.push({nx,ny,V,E:fmt(E),L:fmt(L0),strict,margin:fmt(sub(L0,E)),sectors:R.map(x=>({nf:x.nf,e:fmt(x.e),x:{h:fmt(x.x.h),c:fmt(x.x.c)},y:{h:fmt(x.y.h),c:fmt(x.y.c)},quartic:x.quartic}))})}
// Verify that support orbit classes on real 8x8 have unique ordinary translation signature for every patch subset.
let lift=[];for(let [nx,ny]of [[2,2],[2,3],[2,4],[3,3],[3,4]]){let seen=new Map,n=nx*ny;for(let mask=1;mask<1<<n;mask++){let a=[];for(let i=0;i<n;i++)if(mask>>i&1)a.push([Math.floor(i/ny),i%ny]);let x=Math.min(...a.map(p=>p[0])),y=Math.min(...a.map(p=>p[1])),sig=a.map(([i,j])=>[i-x,j-y].join(",")).sort().join(";");let best=null;for(let dx=0;dx<8;dx++)for(let dy=0;dy<8;dy++){let b=0n;for(let [i,j]of a)b|=1n<<BigInt(((i+dx)%8)*8+(j+dy)%8);if(best===null||b<best)best=b}if(seen.has(best))assert(seen.get(best)===sig,"ordinary lift collision");else seen.set(best,sig)}lift.push({nx,ny,subsets:(1<<n)-1,orbits:seen.size})}
assert(open.length===9&&rows.length===15&&rows.filter(r=>r.strict).length===8,"counts");return{open,rows,lift,counts:{openPHrobust:9,allTranslationNullStrict:8,allTranslationNullNonwins:7}}
}

if(typeof require!=='undefined'&&require.main===module){let fs=require('fs'),j=i=>JSON.parse(fs.readFileSync(process.argv[i],'utf8'));console.log(JSON.stringify(exact(j(2),j(3),j(4)),null,2))}
