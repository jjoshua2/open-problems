function verify(){
const assert=(x,m)=>{if(!x)throw Error(m)};
const N=16, E40=-825;
const pop=m=>{let n=0;while(m){m&=m-1;n++}return n};
const occ=m=>{let a=[];for(let j=0;j<16;j++)if(m>>j&1)a.push(j);return a};
const add=(a,b)=>(((a>>2)+(b>>2))&3)*4+((a+b)&3);
const sub=(a,b)=>(((a>>2)-(b>>2))&3)*4+((a-b)&3);
let eps=Array.from({length:16},(_,k)=>-[2,0,-2,0][k>>2]-[2,0,-2,0][k&3]);
let masks=Array.from({length:8},()=>[]), kin=new Int8Array(65536),mom=new Uint8Array(65536);
for(let m=0;m<65536;m++){let o=occ(m),k=0,t=0;for(let j of o){k=add(k,j);t+=eps[j]}kin[m]=t;mom[m]=k;if(o.length<=7)masks[o.length].push(m)}
let groups=masks.map(ms=>{let g=new Map();for(let m of ms){let id=kin[m]+','+mom[m];if(!g.has(id))g.set(id,{t:kin[m],k:mom[m],ms:[]});g.get(id).ms.push(m)}return [...g.values()]});
function scatter(m,i,j){let s=pop(m&((1<<i)-1))%2?-1:1;m^=1<<i;if(m>>j&1)return null;s*=pop(m&((1<<j)-1))%2?-1:1;return [m|(1<<j),s]}
const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a<0n?-a:a};
const lcm=(a,b)=>a/gcd(a,b)*b;
function bareiss(A){A=A.map(r=>r.slice());let prev=1n,piv=[];for(let k=0;k<A.length;k++){let p=A[k][k];piv.push(String(p));if(p<=0n)return {pass:false,piv};for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++){let a=A[i][j]*p-A[i][k]*A[k][j];assert(a%prev===0n,'div');A[i][j]=a/prev}prev=p}return {pass:true,piv}}
let rows=[],actions=0;
for(let M=0;M<=2;M++){
let nu=5+M,nd=5-M;
let sectors=Array.from({length:16},()=>({count:0,min:100,qmin:100,P:[]}));
for(let u of groups[nu])for(let d of groups[nd]){let k=add(u.k,d.k),t=u.t+d.t,r=sectors[k];r.count+=u.ms.length*d.ms.length;r.min=Math.min(r.min,t);if(40*t>E40)r.qmin=Math.min(r.qmin,t);else{assert(40*t<E40,'tie');for(let a of u.ms)for(let b of d.ms)r.P.push([a,b,t])}}
assert(sectors.reduce((s,r)=>s+r.count,0)===masks[nu].length*masks[nd].length,'census');
for(let K=0;K<16;K++){
let {count,min,qmin,P}=sectors[K],n=P.length;assert(n<=128,'cap');
if(!n){rows.push({M,K,count,min,qmin,n,free:true,scalar:true,weighted:true});continue}
assert(qmin*40>E40,'Q floor');
let ids=new Map(P.map(([a,b],i)=>[a*65536+b,i])), V=Array.from({length:n},()=>Array(n).fill(0n)), Q=new Map(),acts=0;
for(let i=0;i<n;i++){let [a,b,t]=P[i];for(let x of occ(a))for(let y of occ(b))for(let k=0;k<16;k++){
let l=sub(add(x,y),k),u=scatter(a,x,k),d=scatter(b,y,l);if(!u||!d)continue;acts++;let [aa,sa]=u,[bb,sb]=d,v=BigInt(sa*sb),id=aa*65536+bb,ti=kin[aa]+kin[bb];assert(add(mom[aa],mom[bb])===K,'mom');
if(ids.has(id))V[ids.get(id)][i]+=v;else{assert(40*ti>E40,'all P');if(!Q.has(id))Q.set(id,{den:BigInt(40*ti-E40),vec:new Map()});let z=Q.get(id).vec;z.set(i,(z.get(i)||0n)+v)}
}}
actions+=acts;assert(actions<=250000,'actions cap');
for(let i=0;i<n;i++)for(let j=0;j<n;j++)assert(V[i][j]===V[j][i],'sym');
let g=BigInt(40*qmin-E40),denSc=40n*8n*(g+40n*2n*BigInt(Math.min(nu,nd)));
let A=V.map((r,i)=>r.map((v,j)=>v*g*40n+(i===j?BigInt(40*P[i][2]-E40)*denSc/40n:0n)));
let den=40n;for(let {den:d} of Q.values())den=lcm(den,8n*d);
let B=V.map((r,i)=>r.map((v,j)=>v*den/8n+(i===j?BigInt(40*P[i][2]-E40)*den/40n:0n)));
let links=0;
for(let {den:d,vec} of Q.values()){let entries=[...vec].filter(([i,v])=>v!==0n);links+=entries.length;for(let [i,v] of entries)for(let [j,w] of entries)B[i][j]-=5n*v*w*(den/(8n*d))}
let scalar=bareiss(A),weighted=bareiss(B);rows.push({M,K,count,min,qmin,n,free:false,scalar:scalar.pass,weighted:weighted.pass,acts,children:Q.size,links,denSc:String(denSc),den:String(den),scalarPiv:scalar.piv,weightedPiv:weighted.piv,P,V:V.map(r=>r.map(String)),B:B.map(r=>r.map(String))});
}
}
return {eps,actions,rows};
}



console.log(JSON.stringify(verify(),null,2));
