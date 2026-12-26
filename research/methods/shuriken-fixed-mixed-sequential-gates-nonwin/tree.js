function quad(seed,geom,L,mode,order){
let n=12,M=4096,st=seed.states,q=new Float64Array(M);st.forEach((s,i)=>q[s]=seed.q[i]);if(q.reduce((a,b)=>a+b*b,0)!==23249668320)throw Error('seed');let pc=new Uint8Array(M);for(let i=1;i<M;i++)pc[i]=pc[i>>1]+(i&1);
let I=[0,0,1],P=(a,k)=>[k===2?0:1<<a,k===0?0:1<<a,1],mul=(a,b)=>[a[0]^b[0],a[1]^b[1],a[2]*b[2]*((pc[a[1]&b[0]]&1)?-1:1)],tr=a=>[a[0],a[1],a[2]*((pc[a[0]&a[1]]&1)?-1:1)], cache=new Map;
function ex(w){let[x,z,s]=w;if((pc[x]|pc[z]|pc[x&z])&1)return 0n;let k=x*M+z;if(!cache.has(k)){let a=0;for(let t of st)a+=q[t]*q[t^x]*(pc[t&z]&1?-1:1);if(!Number.isSafeInteger(a))throw Error('local');cache.set(k,BigInt(a))}return BigInt(s)*cache.get(k)}
// canonical quad 0,1 on y0; 2,3 y1. vertical gates (0,2),(1,3), horizontal gate (0,1).
let gates=[{a:0,b:2,links:[[1,4],[2,4],[7,10],[8,10]],d:9},{a:1,b:3,links:[[1,4],[2,4],[7,10],[8,10]],d:9},{a:0,b:1,links:[[11,0],[11,1]],d:8}];
gates=gates.filter((g,i)=>mode==='mixed'||mode==='vertical'&&i<2||mode==='horizontal'&&i===2);
if(order==='HV')gates.reverse();
for(let g of gates){let t=[{a:I,b:I,c:BigInt(g.d)}];for(let [a,b]of g.links)for(let k=0;k<3;k++)t.push({a:P(a,k),b:P(b,k),c:k===1?1n:-1n});g.lab=t.flatMap(x=>t.map(y=>({a:[tr(x.a),y.a],b:[tr(x.b),y.b],c:x.c*y.c})));}
// evaluate each local operator via recursive tree elimination; bra product in application order, ket reversed.
let adj=Array.from({length:4},(_,v)=>gates.map((g,i)=>g.a===v||g.b===v?i:-1).filter(i=>i>=0));
let local=Array.from({length:4},()=>I), evalTree=(v,parent)=>{let children=adj[v].filter(i=>i!==parent),ms=children.map(i=>evalTree(gates[i].a===v?gates[i].b:gates[i].a,i)),out=[],pN=parent<0?1:gates[parent].lab.length;
for(let p=0;p<pN;p++){let term=0n;function visit(k,ix,c){if(k<children.length){let i=children[k];for(let j=0;j<ms[k].length;j++)if(ms[k][j])visit(k+1,{...ix,[i]:j},c*ms[k][j]);return}
let bra=I,ket=I;for(let i of adj[v]){let g=gates[i],l=g.lab[ix[i]][g.a===v?'a':'b'];bra=mul(bra,l[0]);ket=mul(l[1],ket)}term+=c*ex(mul(mul(bra,local[v]),ket))}
visit(0,parent<0?{}:{[parent]:p},1n);out.push(term*(parent<0?1n:gates[parent].lab[p].c))}return out};
let roots=[],seen=new Set;for(let v=0;v<4;v++)if(!seen.has(v)){roots.push(v);let todo=[v];while(todo.length){let u=todo.pop();if(seen.has(u))continue;seen.add(u);for(let i of adj[u])todo.push(gates[i].a===u?gates[i].b:gates[i].a)}}let calc=()=>roots.reduce((p,r)=>p*evalTree(r,-1)[0],1n),N=calc();if(N<=0n)throw Error('norm');
let E=0n,parts={internal:0n,vertical:0n,horizontal:0n,reverse:0n};
function bond(A,a,B,b,type){let z=0n;for(let k=0;k<3;k++){local[A]=P(a,k);local[B]=P(b,k);if(A===B)local[A]=mul(P(a,k),P(b,k));z+=BigInt(k===1?-1:1)*calc();local[A]=local[B]=I}parts[type]+=z;E+=z;}
for(let v=0;v<4;v++)for(let[a,b]of seed.edges)bond(v,a,v,b,'internal');
for(let[a,b]of [[0,2],[1,3]])for(let[x,y]of [[1,4],[2,4],[7,10],[8,10]])bond(a,x,b,y,'vertical');
for(let[a,b]of [[0,1],[2,3]])for(let[x,y]of [[11,0],[11,1]]){bond(a,x,b,y,'horizontal');if(L===4)bond(b,x,a,y,'reverse')}
let site=E*10n**12n/(192n*N);return{L,mode,order,N:String(N),E:String(E),parts:Object.fromEntries(Object.entries(parts).map(([k,v])=>[k,String(v)])),siteUpper:String(site),cache:cache.size}}
