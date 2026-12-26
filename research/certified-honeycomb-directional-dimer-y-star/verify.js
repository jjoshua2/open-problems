
// exact integer SPD via proposed Cholesky & integer row-dominance, all hosted JS
function assert(x,m){if(!x)throw Error(m||"assert")}
function bits(x){let c=0;while(x){c+=x&1;x>>=1}return c}
function matrix(n,Nup){let S=Array.from({length:1<<n},(_,i)=>i).filter(i=>bits(i)===Nup),at=new Map(S.map((s,i)=>[s,i]));return {S,at,n:S.length,A:Array.from({length:S.length},()=>new Int32Array(S.length))}}
function ss4(X,i,j,c){for(let k=0;k<X.n;k++){const s=X.S[k],f=((s>>i)^(s>>j))&1;X.A[k][k]+=c*(1-2*f);if(f)X.A[X.at.get(s^((1<<i)|(1<<j)))][k]+=2*c}}
function certify(X,D,delta){const n=X.n,Q=Array.from({length:n},()=>new Float64Array(n));for(let i=0;i<n;i++){for(let j=0;j<=i;j++){let x=X.A[i][j]/D-(i===j?delta:0);for(let k=0;k<j;k++)x-=Q[i][k]*Q[j][k];if(i===j){assert(x>0,"chol proposal "+i+" "+x);Q[i][j]=Math.sqrt(x)}else Q[i][j]=x/Q[j][j]}}
 const scale=1n<<26n,q=Q.map((r,i)=>Array.from(r.slice(0,i+1),v=>BigInt(Math.round(v*Number(scale))))),res=Array(n).fill(0n),diag=Array(n).fill(0n),den=BigInt(D),ss=scale*scale;
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let g=0n;for(let k=0;k<=j;k++)g+=q[i][k]*q[j][k];assert(X.A[i][j]===X.A[j][i]);let e=BigInt(X.A[i][j])*ss-den*g;if(i===j)diag[i]=e;else{e=e<0n?-e:e;res[i]+=e;res[j]+=e}}
 let min=null;for(let i=0;i<n;i++){let d=diag[i]-res[i];assert(d>0n,"DD fail "+i+" "+d);if(min===null||d<min)min=d}
 return min.toString()
}
// 10 physical spins: Y 4 centers+6 leaves. 4 Hstars minus t*4 directional differences.
// weights in units 1/16 for g=1/4,t=3/4. K-LI denomD=2000.
let X=matrix(10,5);let stars=[[0,[1,2,3]]],next=4;for(let k=0;k<3;k++){let ns=[];for(let i=0;i<3;i++)ns.push(i===k?0:next++);stars.push([k+1,ns])}
for(const [c,ns]of stars){for(let i=0;i<3;i++)ss4(X,c,ns[i],(250+(i===0?300:i===1?-300:0)));for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)ss4(X,ns[i],ns[j],125)}
for(let i=0;i<X.n;i++)X.A[i][i]+=7311; // −L=3.6555, D=2000
text({Ydim:X.n,margin:certify(X,2000,.0001)});
// 11-spin open alternating chain, 10 bonds. M=sum P_even−P_odd=−sum alternating S.S, scale 2000, λmax≤4.1675.
let C=matrix(11,5);for(let i=0;i<10;i++)ss4(C,i,i+1,(i%2===0?1:-1)*500);
for(let i=0;i<C.n;i++)C.A[i][i]+=8335;
text({chainDim:C.n,margin:certify(C,2000,.00002)});

// Literal 2D honeycomb oriented NN and same-sublattice NNN geometry; compatible large even primitive tori.
for(const L of [6,8,10,12]){
 const D=[[0,0],[-1,0],[0,-1]],wrap=x=>(x+L)%L,key=(x,y,s)=>x+","+y+","+s,V=[];
 for(let x=0;x<L;x++)for(let y=0;y<L;y++)for(let s=0;s<2;s++)V.push(key(x,y,s));
 function N(v){const [x,y,s]=v.split(",").map(Number);return D.map(([a,b])=>key(wrap(x+(s?-a:a)),wrap(y+(s?-b:b)),1-s))}
 function bond(a,b){return [a,b].sort().join("|")}
 function cnt(M,k,w=1){M.set(k,(M.get(k)||0)+w)}
 let nn=new Map,nnn=new Map,by=[new Map,new Map,new Map];
 for(const v of V){let a=N(v);assert(new Set(a).size===3);a.forEach((u,i)=>{assert(N(u)[i]===v);cnt(nn,bond(v,u));cnt(by[i],bond(v,u))});for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)cnt(nnn,bond(a[i],a[j]))}
 assert(nn.size===3*V.length/2&&Array.from(nn.values()).every(x=>x===2)&&nnn.size===3*V.length&&Array.from(nnn.values()).every(x=>x===1));
 assert(by.every(m=>m.size===V.length/2&&Array.from(m.values()).every(x=>x===2)));
 let yCenters=new Map,yNN=new Map,yNNN=new Map,ordA=new Map,ordB=new Map;
 for(const v of V){
  let centers=[v,...N(v)],support=new Set(centers.flatMap(c=>[c,...N(c)]));assert(support.size===10);
  for(const c of centers){cnt(yCenters,c);let a=N(c);for(const u of a)cnt(yNN,bond(c,u));for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)cnt(yNNN,bond(a[i],a[j]));cnt(ordA,bond(c,a[0]));cnt(ordB,bond(c,a[1]))}
 }
 assert(Array.from(yCenters.values()).every(x=>x===4)&&yNN.size===nn.size&&Array.from(yNN.values()).every(x=>x===8)&&yNNN.size===nnn.size&&Array.from(yNNN.values()).every(x=>x===4));
 for(const [M,k]of [[ordA,0],[ordB,1]])assert(M.size===by[k].size&&Array.from(M.entries()).every(([e,v])=>v===8&&by[k].has(e)));
 let chA=new Map,chB=new Map;
 for(const v0 of V.filter(v=>v.endsWith(",0"))){let p=v0,path=[p];for(let j=0;j<10;j++){let n=N(p)[j%2];cnt(j%2?chB:chA,bond(p,n));p=n;path.push(p)}assert(new Set(path).size===11)}
 for(const [M,k]of [[chA,0],[chB,1]])assert(M.size===by[k].size&&Array.from(M.entries()).every(([e,v])=>v===5&&by[k].has(e)));
}
text("PASS literal honeycomb 4 tori Y site/edge and 11-spin path color cover")
