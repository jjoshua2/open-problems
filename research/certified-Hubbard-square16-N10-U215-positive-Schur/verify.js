function verify(){
const assert=(x,m)=>{if(!x)throw Error(m)},N=16,E320=-6573,U320=43,epsi=43n;
const pop=m=>{let n=0;while(m){m&=m-1;n++}return n},occ=m=>{let a=[];for(let j=0;j<16;j++)if(m>>j&1)a.push(j);return a},add=(a,b)=>(((a>>2)+(b>>2))&3)*4+((a+b)&3),sub=(a,b)=>(((a>>2)-(b>>2))&3)*4+((a-b)&3),dot=(a,b)=>(((a>>2)*(b>>2)+(a&3)*(b&3))&3),phase=i=>[[1,0],[0,1],[-1,0],[0,-1]][i&3];
let eps=Array.from({length:16},(_,k)=>-[2,0,-2,0][k>>2]-[2,0,-2,0][k&3]),bonds=new Set,steps=[4,12,1,3],orth=0,graph=0;
for(let x=0;x<16;x++)for(let d of steps){let y=add(x,d);bonds.add([x,y].sort((a,b)=>a-b).join(','))}assert(bonds.size===32,'bond count');
for(let k=0;k<16;k++)for(let l=0;l<16;l++){let a=0,b=0;for(let x=0;x<16;x++){let z=phase(dot(sub(k,l),x));a+=z[0];b+=z[1]}assert(a===(k===l?16:0)&&b===0,'Fourier orth');orth++}
for(let k=0;k<16;k++)for(let x=0;x<16;x++){let a=0,b=0;for(let d of steps){let z=phase(dot(k,add(x,d)));a-=z[0];b-=z[1]}let z=phase(dot(k,x));assert(a===eps[k]*z[0]&&b===eps[k]*z[1],'graph');graph++}
let masks=Array.from({length:8},()=>[]),kin=new Int8Array(65536),mom=new Uint8Array(65536);
for(let m=0;m<65536;m++){let o=occ(m),k=0,t=0;for(let j of o){k=add(k,j);t+=eps[j]}kin[m]=t;mom[m]=k;if(o.length<=7)masks[o.length].push(m)}
let groups=masks.map(ms=>{let g=new Map;for(let m of ms){let id=kin[m]+','+mom[m];if(!g.has(id))g.set(id,{t:kin[m],k:mom[m],ms:[]});g.get(id).ms.push(m)}return [...g.values()]});
function scatter(m,i,j){let s=pop(m&((1<<i)-1))%2?-1:1;m^=1<<i;if(m>>j&1)return null;s*=pop(m&((1<<j)-1))%2?-1:1;return [m|(1<<j),s]}
const abs=a=>a<0n?-a:a,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a||1n},R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]},plus=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],minus=(a,b)=>plus(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],str=a=>a.map(String),matstr=M=>M.map(r=>r.map(str)),zero=n=>Array.from({length:n},()=>Array.from({length:n},()=>R(0))),mm=(a,b)=>a.map((r,i)=>r.map((_,j)=>r.reduce((s,v,k)=>plus(s,mul(v,b[k][j])),R(0)))),madd=(a,b)=>a.map((r,i)=>r.map((v,j)=>plus(v,b[i][j]))),sym=a=>a.every((r,i)=>r.every((v,j)=>eq(v,a[j][i])));
function ldl(A){assert(sym(A),"non-symmetric");A=A.map(r=>r.slice());let piv=[];for(let k=0;k<A.length;k++){let p=A[k][k];piv.push(str(p));if(p[0]<=0n)return{pass:false,piv};for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++)A[i][j]=minus(A[i][j],div(mul(A[i][k],A[k][j]),p))}return{pass:true,piv}}
function inv(A){let n=A.length,B=A.map((r,i)=>r.concat(r.map((_,j)=>R(+(i===j)))));for(let k=0;k<n;k++){let d=B[k][k];assert(d[0]>0n,"inverse pivot");B[k]=B[k].map(v=>div(v,d));for(let i=0;i<n;i++)if(i!==k){let q=B[i][k];B[i]=B[i].map((v,j)=>minus(v,mul(q,B[k][j])))}}let C=B.map(r=>r.slice(n)),D=mm(A,C);assert(D.every((r,i)=>r.every((v,j)=>eq(v,R(+(i===j))))),'inverse exact');return C}
let rows=[],childrenBank=[],actions=0,census=0,ret=[];
for(let M=0;M<=2;M++){
let nu=5+M,nd=5-M,sectors=Array.from({length:16},()=>({count:0,min:100,qmin:100,P:[]}));
for(let u of groups[nu])for(let d of groups[nd]){let K=add(u.k,d.k),t=u.t+d.t,r=sectors[K];r.count+=u.ms.length*d.ms.length;r.min=Math.min(r.min,t);if(320*t>E320)r.qmin=Math.min(r.qmin,t);else{assert(320*t<E320,'tie');for(let a of u.ms)for(let b of d.ms)r.P.push([a,b,t])}}
const expected=masks[nu].length*masks[nd].length;
assert(sectors.reduce((s,r)=>s+r.count,0)===expected,'grouped census');census+=expected;
// Independent literal all-pair census compares grouped counts/minima/retained multiplicities.
let brute=Array.from({length:16},()=>({count:0,min:100,qmin:100,p:0}));for(let a of masks[nu])for(let b of masks[nd]){let K=add(mom[a],mom[b]),t=kin[a]+kin[b],r=brute[K];r.count++;r.min=Math.min(r.min,t);if(320*t>E320)r.qmin=Math.min(r.qmin,t);else r.p++}
for(let K=0;K<16;K++){let a=sectors[K],b=brute[K];assert(a.count===b.count&&a.min===b.min&&a.qmin===b.qmin&&a.P.length===b.p,'brute census')}
let pcount=sectors.reduce((s,r)=>s+r.P.length,0);assert(pcount===[49,24,0][M],"P total cap");ret.push(pcount);
for(let K=0;K<16;K++){
let {count,min,qmin,P}=sectors[K],n=P.length;assert(n<=6,'block cap');
if(!n){assert(320*min>E320,'free floor');rows.push({M,K,count,min,qmin,n,free:true,weighted:true,positive:true});continue}
assert(qmin*320>E320,'Q floor');let ids=new Map(P.map(([a,b],i)=>[a*65536+b,i])),V=Array.from({length:n},()=>Array(n).fill(0n)),Q=new Map,acts=0;
for(let i=0;i<n;i++){let [a,b,t]=P[i];for(let x of occ(a))for(let y of occ(b))for(let k=0;k<16;k++){
let l=sub(add(x,y),k),u=scatter(a,x,k),d=scatter(b,y,l);if(!u||!d)continue;acts++;let [aa,sa]=u,[bb,sb]=d,v=BigInt(sa*sb),id=aa*65536+bb,ti=kin[aa]+kin[bb];assert(add(mom[aa],mom[bb])===K,'mom');
if(ids.has(id))V[ids.get(id)][i]+=v;else{assert(320*ti>E320,'all P');if(!Q.has(id))Q.set(id,{den:BigInt(320*ti-E320),vec:new Map});let z=Q.get(id).vec;z.set(i,(z.get(i)||0n)+v)}
}}
actions+=acts;assert(actions<=250000,'actions cap');
for(let i=0;i<n;i++)for(let j=0;j<n;j++)assert(V[i][j]===V[j][i],'sym');
let D=V.map(r=>r.map(v=>R(43n*v,320n))),Mmat=D.map((r,i)=>r.map((v,j)=>plus(v,R(i===j?epsi:0n,320n)))),S=zero(n),links=0,cells=[];
for(let [id,{den:d,vec}] of Q){let entries=[...vec].filter(([i,v])=>v!==0n);links+=entries.length;cells.push([id,String(d),entries.map(([i,v])=>[i,String(v)])]);for(let [i,v] of entries)for(let [j,w] of entries)S[i][j]=plus(S[i][j],R(1849n*v*w,320n*d))}
let old=D.map((r,i)=>r.map((v,j)=>minus(plus(v,R(i===j?BigInt(320*P[i][2]-E320):0n,320n)),S[i][j])));
let A=madd(Mmat,S),mp=ldl(Mmat),ap=ldl(A);assert(mp.pass&&ap.pass,"positive interaction matrix");let invA=inv(A),Z=mm(mm(Mmat,invA),Mmat),newC=Z.map((r,i)=>r.map((v,j)=>plus(v,R(i===j?BigInt(320*P[i][2]-E320)-epsi:0n,320n))));
let ol=ldl(old),ne=ldl(newC);rows.push({M,K,count,min,qmin,n,free:false,weighted:ol.pass,positive:ne.pass,acts,children:Q.size,links,P,V:V.map(r=>r.map(String)),S:matstr(S),Mmat:matstr(Mmat),A:matstr(A),invA:matstr(invA),old:matstr(old),newC:matstr(newC),Mproof:mp,Aproof:ap,oldProof:ol,newProof:ne});childrenBank.push({M,K,cells});
}
}
assert(census===40060384&&actions===16848,"donor census/action");
let hf=4123;assert(pop(hf)===5&&kin[hf]===-12&&mom[hf]===0,"Slater");const k0=rows.find(r=>r.M===0&&r.K===0);assert(k0.n===1&&k0.P[0][0]===hf&&k0.P[0][1]===hf,"codim1");let counts=[0,1,2].map(M=>{let a=rows.filter(r=>r.M===M&&(M!==0||r.K!==0));return{M,expected:a.length,free:a.filter(r=>r.free).length,weighted:a.filter(r=>r.weighted).length,positive:a.filter(r=>r.positive).length}});let pass=counts.every(r=>r.positive===r.expected),matched=counts.every(r=>r.weighted===r.expected);return{eps,E320,U320,graph,orth,census,ret,actions,children:rows.reduce((s,r)=>s+(r.children||0),0),links:rows.reduce((s,r)=>s+(r.links||0),0),counts,pass,matched,rows,childrenBank};
}
if(typeof module!=="undefined"&&require.main===module)console.log(JSON.stringify(verify(),null,2))