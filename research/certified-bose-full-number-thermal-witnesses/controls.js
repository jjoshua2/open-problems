function controls(){
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],fmt=x=>x.join("/"),O=Q(1),Z=Q(0),assert=(x,m)=>{if(!x)throw Error(m)};
function coef(M,N,q){let a=Array.from({length:N+1},(_,k)=>k===0?O:Z);for(let j=0;j<M;j++){let b=[];for(let k=0;k<=N;k++){let x=Z;for(let n=0;n<=k;n++)x=add(x,mul(a[k-n],pow(q,n*(n-1)/2)));b.push(x)}a=b}return a}
let atomic=[];for(let V of [2,3,4,5,6,8])for(let q of [Q(1),Q(1,2),Q(1,10),Q(1,100)]){let z=coef(V,V,q)[V],r=coef(V-1,V,q),p=r.map((_,n)=>div(mul(pow(q,n*(n-1)/2),r[V-n]),z));assert(cmp(p.reduce((s,x)=>add(s,x),Z),O)===0n&&cmp(p.reduce((s,x,n)=>add(s,mul(x,Q(n))),Z),O)===0n,"mean one");for(let k=1;k<V;k++)assert(cmp(pow(p[k],2),mul(p[k-1],p[k+1]))>=0n,"log concavity");let pair=div(coef(V-2,V-2,q)[V-2],z);assert(cmp(p[1],Q(21,100))>0n&&cmp(pair,Q(441,10000))>0n,"uniform atomic p11");
atomic.push({V,q:fmt(q),p1:fmt(p[1]),p11:fmt(pair)})}
let number=[];for(let N of [1,2,3,4,5]){let states=[];for(let a=0;a<=N;a++)for(let b=0;b<=N-a;b++)states.push([a,b,N-a-b]);let key=a=>a.join(","),index=new Map(states.map((a,i)=>[key(a),i])),n=states.length,mat=()=>Array.from({length:n},()=>Array(n).fill(0n)),H=mat(),J=mat(),K=mat();
for(let[c,a]of states.entries()){H[c][c]=7n*BigInt(a.reduce((s,x)=>s+x*(x-1)/2,0));for(let [i,j]of [[0,1],[1,0],[1,2],[2,1]])if(a[j]>0){let b=a.slice();b[j]--;b[i]++;let r=index.get(key(b)),t=BigInt(a[j]);H[r][c]-=t;J[r][c]=H[r][c]*BigInt(a[1]-b[1]);K[r][c]+=(i===1||j===1)?t:0n;}}
for(let r=0;r<n;r++)for(let c=0;c<n;c++){assert(BigInt(states[r][1]-states[c][1])*J[r][c]===K[r][c],"density fsum operator");assert(states[r].reduce((x,y)=>x+y,0)===N&&states[c].reduce((x,y)=>x+y,0)===N,"fixed N")}
number.push({N,dim:n,entries:n*n})}
return{atomic,number,atomic_tests:atomic.length,number_operator_entries:number.reduce((s,x)=>s+x.entries,0),zero_hopping_QFI_F:0,unit_density_logconcavity_threshold:"21/100"};
}
if(typeof require!=="undefined"&&require.main===module)console.log(JSON.stringify(controls(),null,2))
