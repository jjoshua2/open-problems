function audit(bank,old,r){
const G=bank.G.map(row=>row.map(BigInt)),K=bank.K.map(row=>row.map(BigInt)),n=35,T=10n**12n,ck=(x,m)=>{if(!x)throw Error(m)},abs=x=>x<0n?-x:x,gcd=(x,y)=>{x=abs(x);y=abs(y);while(y)[x,y]=[y,x%y];return x},floor=(a,b)=>a/b-(a%b<0n?1n:0n),str=a=>JSON.stringify(a,(_,v)=>typeof v=="bigint"?String(v):v);
ck(G.length==n&&K.length==n&&G.every((row,i)=>row.length==n&&row.every((x,j)=>x==G[j][i]))&&K.every((row,i)=>row.length==n&&row.every((x,j)=>x==K[j][i])),"symmetry");
function reverse(A){A=A.map(row=>row.slice());let p=1n,out=[];for(let i=n-1;i>=0;i--){let d=A[i][i];out.push(d);ck(d>0n,"reverse positive");for(let j=0;j<i;j++)for(let k=0;k<=j;k++){let v=d*A[j][k]-A[j][i]*A[i][k];ck(v%p==0n,"division");A[j][k]=A[k][j]=v/p}p=d}return out}
const determinant=A=>{let z=reverse(A);return {positive:z.length,det:String(z.at(-1)),digits:z.map(x=>String(x).length),pivots:z.map(String)}};
let gram=determinant(G);ck(gram.det==r.gram.piv.at(-1),"gram determinant");
const dot=(M,q,v=q)=>q.reduce((a,x,i)=>a+x*M[i].reduce((b,y,j)=>b+y*v[j],0n),0n),q=r.proposal.q.map(BigInt),seed=old.q.map(BigInt),raw=old.raw.map(BigInt);
ck(q.length==n&&q.every(x=>abs(x)<=T)&&q.some(x=>abs(x)==T),"frozen q scale");
let N=dot(G,q),E=dot(K,q),D=4n*N,lo=floor(T*E,D),up=-floor(-T*E,D);ck(N==BigInt(r.N)&&E==BigInt(r.K)&&up==BigInt(r.upper)&&lo==BigInt(r.floor),"Rayleigh");
ck(dot(G,seed)==BigInt(old.old.norm)&&dot(K,seed)==BigInt(old.K3[0][0]),"old seed");
for(let [i,v] of [seed,raw,old.metric.map(BigInt)].entries())for(let [j,w] of [seed,raw,old.metric.map(BigInt)].entries())ck(dot(G,v,w)==BigInt(old.G3[i][j])&&dot(K,v,w)==BigInt(old.K3[i][j]),"prior 3 matrix");
let tests={};for(let [k,z] of [["bracket",r.tries[0]],["material",r.material],["matched",r.matched],["stretch",r.stretch]]){let t=BigInt(z.tick),A=K.map((row,i)=>row.map((v,j)=>T*v-4n*t*G[i][j]));let result=determinant(A);ck(z.pass&&result.det==z.piv.at(-1),"shift determinant "+k);tests[k]={tick:z.tick,...result}}
ck(BigInt(tests.bracket.tick)==lo-1n&&BigInt(tests.material.tick)==-20965214260445n&&BigInt(tests.matched.tick)==-20949394964685n&&BigInt(tests.stretch.tick)==-21194154000000n,"prelock");
let actualBaselineGain=floor(T*dot(K,seed)-4n*dot(G,seed)*up,4n*dot(G,seed)),strictRawGain=BigInt(old.result.raw.interval[0])-up,endpointGain=-20939773844938n-up,rank2EndpointGain=-20948394964685n-up;
return {gram,tests,N:String(N),K:String(E),q:r.proposal.q,lower:tests.bracket.tick,upper:String(up),actualBaselineGain:String(actualBaselineGain),strictRawGain:String(strictRawGain),endpointGain:String(endpointGain),rank2EndpointGain:String(rank2EndpointGain),nominalMiss:String(up+21194154000000n)}
}
if(typeof module!=="undefined"&&require.main===module){let fs=require("fs"),args=process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,"utf8")));console.log(JSON.stringify(audit(...args),null,2))}
