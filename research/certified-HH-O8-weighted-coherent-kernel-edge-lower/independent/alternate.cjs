function audit(input){
const assert=(x,m)=>{if(!x)throw Error(m)},D=10n**12n,L6=-3103863037102n,U=-10436810487520n,A8=-10420831400038n;
const bits=n=>{let c=0;for(;n;n&=n-1)c++;return c},F=(n,d=1n)=>[BigInt(n),BigInt(d)],mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-a[1]*b[0],floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b);
const Q=Object.fromEntries(Object.entries(input).map(([k,v])=>[k,v.map(BigInt)]));for(let q of Object.values(Q))assert(q.length===4900&&q.every(x=>x>0n),"witness");
let states=[];for(let x=0;x<65536;x++)if(bits(x&255)===4&&bits(x>>>8)===4)states.push(x);assert(states.length===4900,"sector");let ids=new Map(states.map((s,i)=>[s,i])),edges=[],neighbors=states.map(()=>[]),d=states.map(x=>bits((x>>>8)&x&255)),charge=states.map(x=>Array.from({length:8},(_,i)=>((x>>>i)&1)+((x>>>(8+i))&1)-1));for(let i=0;i<states.length;i++){
 let x=states[i];assert(charge[i].reduce((a,b)=>a+b,0)===0 && charge[i].reduce((a,b)=>a+b*b,0)===2*d[i],"charge");
 for(let off of [0,8])for(let p=0;p<7;p++)for(let [a,b] of [[off+p,off+p+1],[off+p+1,off+p]]){if(!(x&(1<<a))||(x&(1<<b)))continue;let sg=bits(x&((1<<a)-1)),y=x^(1<<a);sg+=bits(y&((1<<b)-1));y|=1<<b;assert(sg%2===0,"CAR sign");let j=ids.get(y);assert(j!==undefined,"sector closure");neighbors[i].push(j);if(i<j){assert(charge[i].reduce((s,c,k)=>s+(c-charge[j][k])**2,0)===2,"kernel separation");edges.push([i,j]);}}
 assert(new Set(neighbors[i]).size===neighbors[i].length,"duplicate hop");
}assert(edges.length===19600,"edges");for(let i=0;i<4900;i++)for(let j of neighbors[i])assert(neighbors[j].includes(i),"symmetry");
let q=Q.q6, s=neighbors.map(nb=>nb.reduce((a,j)=>a+q[j],0n));let priorMin=null;for(let i=0;i<4900;i++){assert(s[i]>0n,"isolated");let row=(6n*BigInt(d[i])*q[i]-s[i])*D-L6*q[i];assert(row>=0n,"prior row");if(priorMin===null||priorMin>row)priorMin=row;}
let exp4=F(0),exp8=F(0),fac=1n;for(let n=0;n<=7;n++){if(n)fac*=BigInt(n);exp4=add(exp4,F(4n**BigInt(n),fac));exp8=add(exp8,F(8n**BigInt(n),fac));}assert(cmp(exp4,F(50))>0&&cmp(exp8,F(1000))>0,"exp");
let controls=[],selected=[],alloc=Array(4900).fill(0n);for(let[i,j]of edges){alloc[i]+=q[j];alloc[j]+=q[i]}for(let i=0;i<4900;i++)assert(alloc[i]===s[i],"allocate each endpoint exactly once");
let qnorm=q.reduce((a,b)=>a+b*b,0n);
for(let gb of [20n,10n,4n,2n,1n])for(let kind of ["unweighted","detBalanced","balanced"]){
 let V=Array(4900).fill(0n),minEdge=null,maxEdge=0n;
 for(let [i,j] of edges){let x=q[i],y=q[j],r=F(y,x),ri=F(x,y),aa,bb,eta,di,dj;
 if(kind==="unweighted"){aa=div(add(r,ri),F(gb));bb=F(1,4*Math.max(neighbors[i].length,neighbors[j].length));eta=mul(F(999,1000),F((x*y)**2n,(x*x+y*y)**2n));}
 else{aa=F(2,gb);let bi=F(x,4n*s[i]),bj=F(y,4n*s[j]);bb=cmp(bi,bj)<=0n?bi:bj;eta=kind==="balanced"?F(49,100):F(999,4000);}
 let delta=mul(div(mul(aa,bb),add(aa,bb)),eta);
 // Exact scalar positivity: delta*(a+b)=eta*a*b; determinant = delta^2 and delta<min(a,b).
 assert(cmp(delta,aa)<0&&cmp(delta,bb)<0&&cmp(delta,F(0))>0,"scalar guard");
 di=kind==="unweighted"?delta:mul(delta,r);dj=kind==="unweighted"?delta:mul(delta,ri);
 for(let[k,z] of [[i,di],[j,dj]]){let v=z[0]*D/z[1];assert(v>=0n&&v*z[1]<=z[0]*D&&(v+1n)*z[1]>z[0]*D,"downward floor");V[k]+=v;if(minEdge===null||v<minEdge)minEdge=v;if(v>maxEdge)maxEdge=v;}
 }
 let lo=V.reduce((a,b)=>a<b?a:b),hi=V.reduce((a,b)=>a>b?a:b),avg=V.reduce((a,v,i)=>a+v*q[i]*q[i],0n);controls.push({gb:String(gb),kind,minEdge:String(minEdge),maxEdge:String(maxEdge),minV:String(lo),maxV:String(hi),avgNum:String(avg),avgDen:String(D*qnorm),diagonalL:String(L6-8n*D+lo)});
 if(kind!=="balanced"||!Q["q"+gb])continue;let v=Q["q"+gb],M=v.map((x,i)=>((gb-1n)*D*6n*BigInt(d[i])+gb*V[i])*x);
 for(let[i,j]of edges){M[i]-=(gb-1n)*D*v[j];M[j]-=(gb-1n)*D*v[i];}
 let fs=M.map((y,i)=>floor(y,gb*v[i])),l=fs.reduce((a,b)=>a<b?a:b),hiF=fs.reduce((a,b)=>a>b?a:b),mar=M.map((y,i)=>y-gb*l*v[i]);assert(mar.every(x=>x>=0n),"effective row");
 let Z=v.reduce((a,x)=>a+x*x,0n),H=M.reduce((a,x,i)=>a+x*v[i],0n),num=-8n*D*gb+L6+gb*l,L=floor(num,gb);
 selected.push({gb:String(gb),effL:String(l),effMaxFloor:String(hiF),globalL:String(L),globalRational:[String(num),String(gb*D)],gain:String(L-(L6-8n*D)),min:String(mar.reduce((a,b)=>a<b?a:b)),bad:0,Z:String(Z),H:String(H)});
}
let L=selected.map(r=>BigInt(r.globalL)).reduce((a,b)=>a>b?a:b),A6=L6-8n*D,dc=A8-A6,P=10n**8n,physical=[];
for(let strong of [false,true])for(let k of strong?[36353n,36354n]:[3183n,3184n]){
 let m=(P-k)*A8+k*L-P*U,w=(strong?dc*D:8n*D*D)*k*(P-k),sq=m*m-w,derivative=!strong||4n*dc*(P-k)>=D*k;physical.push({strong,p:String(k),margin:String(m),sqrtSquared:String(w),squareMargin:String(sq),derivative,pass:m>0n&&sq>0n&&derivative});
}
assert(physical[0].pass&&!physical[1].pass&&physical[2].pass&&!physical[3].pass,"physical exact grid");
return{priorMin:String(priorMin),degree:[Math.min(...neighbors.map(v=>v.length)),Math.max(...neighbors.map(v=>v.length))],edges:edges.length,controls,selected,physical,interval:{L:String(L),U:String(U),width:String(U-L)},checks:{allocated:4900,centerDistances:19600,priorRows:4900,effectiveRows:14700,edgePotentialFloors:15*2*19600,positiveKernel:true}}}

if(typeof require!=="undefined"&&require.main===module){const fs=require("node:fs"),path=require("node:path"),crypto=require("node:crypto");let root=process.argv[2]||".",index=[{"name":"q6","start":0,"count":3000,"sha":"7287c0d3419e1a1208a2fac9878551eec5e05f49"},{"name":"q6","start":3000,"count":1900,"sha":"96891dccaf724b624316947673711306d0baa344"},{"name":"q10","start":0,"count":3000,"sha":"205bd53694f3828087c7d789608262400d84bafc"},{"name":"q10","start":3000,"count":1900,"sha":"c5d1363e075a34987db2ca7a48445ddb7e77d158"},{"name":"q4","start":0,"count":3000,"sha":"2098f86d56b85da6fda9a3523a0412b1ebec736f"},{"name":"q4","start":3000,"count":1900,"sha":"c1be418da89faff68a9a0eb46a6922b8e34c811f"},{"name":"q2","start":0,"count":3000,"sha":"10fc81af56608c12b61a935fc931c447590579d6"},{"name":"q2","start":3000,"count":1900,"sha":"435ca4bcfea9b7710d57ac7c9527ac5799ede3c0"}],input={};for(let x of index){let raw=fs.readFileSync(path.join(root,"chunks",x.sha+".json"));if(crypto.createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex")!==x.sha)throw Error("hash "+x.sha);let q=JSON.parse(raw);input[x.name]??=[];if(input[x.name].length!==x.start||q.length!==x.count)throw Error("offset");input[x.name].push(...q);}console.log(JSON.stringify(audit(input),null,2));}
