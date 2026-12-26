function alternate(rows){
const pc=x=>x.toString(2).split("1").length-1;
const N=16, full=65535, idx=(x,y)=>((x%4+4)%4)*4+(y%4+4)%4, xy=i=>[i>>2,i&3], make=(f,flip)=>({p:Array.from({length:N},(_,i)=>idx(...f(...xy(i)))),flip});
const gx=make((x,y)=>[x+1,y],1),gy=make((x,y)=>[x,y+1],1),rot=make((x,y)=>[-y,x],0),ref=make((x,y)=>[x,-y],0),id=make((x,y)=>[x,y],0),gens=[gx,gy,rot,ref];
const comp=(a,b)=>({p:b.p.map(i=>a.p[i]),flip:a.flip^b.flip}), key=g=>g.p.join(",")+";"+g.flip;
let G=[id],seen=new Set([key(id)]);for(let i=0;i<G.length;i++)for(let g of gens){let h=comp(g,G[i]),k=key(h);if(!seen.has(k)){seen.add(k);G.push(h)}}
if(G.length!==128)throw Error("group");
let closure=0;for(let a of G)for(let b of G){if(!seen.has(key(comp(a,b))))throw Error("closure");closure++}
const apply=(g,x)=>{let y=0;for(let i=0;i<N;i++)if(x&(1<<i))y|=1<<g.p[i];return g.flip?full^y:y};
const parity=i=>(xy(i)[0]+xy(i)[1])%2;let even=0;for(let i=0;i<N;i++)if(parity(i)===0)even|=1<<i;
for(let g of G)for(let i=0;i<N;i++)if((parity(i)^parity(g.p[i]))!==g.flip)throw Error("parity");
const bfs=x=>{let q=[x],s=new Set(q);for(let i=0;i<q.length;i++)for(let g of gens){let y=apply(g,q[i]);if(!s.has(y)){s.add(y);q.push(y)}}return q};
let q=new Map;for(let [m,c,k] of rows){let orb=bfs(m);if(orb.length!==k||Math.min(...orb)!==m||BigInt(c)<=0n)throw Error("orbit");for(let x of orb){if(pc(x)!==8||q.has(x))throw Error("rank");q.set(x,(pc(x&even)%2?-1n:1n)*BigInt(c));}}
if(q.size!==12870||rows.length!==179)throw Error("census");
let edges=[];for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){let [x,y]=xy(i),[u,v]=xy(j),dx=Math.abs(x-u),dy=Math.abs(y-v);if((dx===0&&(dy===1||dy===3))||(dy===0&&(dx===1||dx===3)))edges.push([i,j]);}
if(edges.length!==32)throw Error("bonds");let wraps=edges.filter(([i,j])=>{let a=xy(i),b=xy(j);return Math.abs(a[0]-b[0])===3||Math.abs(a[1]-b[1])===3}).length;if(wraps!==8)throw Error("wraps");
let F=0n,H=0n,M=0n,transitions=0;for(let [m,c] of q){F+=c*c;let z=Array.from({length:N},(_,i)=>((m>>i)&1)?1n:-1n);M+=c*c*z.reduce((s,v,i)=>s+(parity(i)?-v:v),0n)/2n;for(let [i,j] of edges){H+=z[i]*z[j]*c*c;if(z[i]!==z[j]){let n=m^(1<<i)^(1<<j);H+=2n*c*q.get(n);transitions++}}}
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,rat=(a,b)=>{let g=gcd(a,b);return[a/g,b/g].map(String)};
if(H*1000000000n>=-673596411n*64n*F||M*M*10000000n<=373433n*3n*(16n*F)**2n)throw Error("not strict");
function orbit(m,kind){
let h={};for(let g of G){let a=m.map(i=>g.p[i]),v;if(kind===1)v=String(a[0]);else if(kind===2)v=a.slice().sort((a,b)=>a-b).join(",");else if(kind===3)v=a.slice(0,2).sort((a,b)=>a-b).join(",")+";"+a[2];else v=[a.slice(0,2).sort((a,b)=>a-b).join(","),a.slice(2).sort((a,b)=>a-b).join(",")].sort().join(";");
h[v]=(h[v]||0)+1}return Object.entries(h).sort()}
let f=orbit([0],1),p=orbit([0,4],2);if(f.length!==16||f.some(x=>x[1]!==8)||p.length!==32||p.some(x=>x[1]!==4))throw Error("multiplicity");
let cases=[[[0,4],[0,12],2],[[0,4,5],[3,7,4],3],[[0,4,5,9],[4,8,9,13],4]],aliases=0;
for(let [a,b,k] of cases){if(JSON.stringify(orbit(a,k))!==JSON.stringify(orbit(b,k)))throw Error("alias");aliases++}
return {group:G.length,closure,parityChecks:G.length*N,orbits:rows.length,rank:q.size,nonzero:q.size,bonds:edges.length,wraps,directedSpinSwaps:transitions,norm:String(F),rawH4:String(H),rawM:String(M),E:rat(H,64n*F),mag:rat(M,16n*F),magSquaredThird:rat(M*M,3n*(16n*F)**2n),fieldMultiplicity:8,NNMultiplicity:4,aliases};
}