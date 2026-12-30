function peer(rows,bank){
const check=(x,m)=>{if(!x)throw Error(m)},eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const G=(a,b)=>{a=a<0n?-a:a;while(b){[a,b]=[b,a%b]}return a},f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let c=G(a,b);return [a/c,b/c]},add=(a,b)=>f(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>f(a[0]*b[0],a[1]*b[1]),div=(a,b)=>f(a[0]*b[1],a[1]*b[0]),zero=f(0),one=f(1),str=a=>a.map(String),ms=A=>A.map(r=>r.map(str));
const mat=(n,fn)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>fn(i,j))),prod=(A,B)=>mat(A.length,(i,j)=>A[i].reduce((s,x,k)=>add(s,mul(x,B[k][j])),zero));
function inv(A){let n=A.length,X=A.map((r,i)=>r.concat(Array.from({length:n},(_,j)=>i===j?one:zero)));for(let i=0;i<n;i++){let a=X[i][i];check(a[0]>0n,"inverse pivot");X[i]=X[i].map(x=>div(x,a));for(let j=0;j<n;j++)if(j!==i){let t=X[j][i];X[j]=X[j].map((x,k)=>sub(x,mul(t,X[i][k])))}}return X.map(r=>r.slice(n))}
function det(A){if(!A.length)return one;return A[0].reduce((s,a,j)=>add(s,mul(j%2?neg(a):a,det(A.slice(1).map(r=>r.filter((_,k)=>k!==j))))),zero)} 
function syl(A){let n=A.length,z=[];for(let i=1;i<=n;i++){let v=det(A.slice(n-i).map(r=>r.slice(n-i)));z.push(str(v));if(v[0]<=0n)return {pass:false,minors:z}}return {pass:true,minors:z}}
const pc=new Uint8Array(65536),tx=new Int8Array(65536),ty=new Int8Array(65536),en=new Int8Array(65536),list=Array.from({length:17},()=>[]),cos=[1,0,-1,0],orb=Array.from({length:16},(_,i)=>-2*(cos[i>>2]+cos[i&3]));
for(let a=1;a<65536;a++){let b=a&(a-1),k=31-Math.clz32(a^b);pc[a]=pc[b]+1;tx[a]=(tx[b]+(k>>2))&3;ty[a]=(ty[b]+(k&3))&3;en[a]=en[b]+orb[k];list[pc[a]].push(a)}
const occ=a=>Array.from({length:16},(_,i)=>i).filter(i=>a&(1<<i)),key=(a,b)=>65536*a+b,K=(a,b)=>4*((tx[a]+tx[b])&3)+((ty[a]+ty[b])&3);
function move(a,x,k){if(x===k)return [a,1];if(a&(1<<k))return null;let lo=Math.min(x,k),hi=Math.max(x,k),mask=((1<<hi)-1)^((1<<(lo+1))-1);return [a^(1<<x)^(1<<k),pc[a&mask]%2?-1:1]}
let counts=[],census=0,actions=0,children=0,links=0,out=[];
for(let M=0;M<=2;M++){let stat=Array.from({length:16},()=>({count:0,min:100,qmin:100,P:[]}));for(let a of list[5+M])for(let b of list[5-M]){let r=stat[K(a,b)],e=en[a]+en[b];r.count++;r.min=Math.min(r.min,e);if(e<=-21)r.P.push([a,b,e]);else r.qmin=Math.min(r.qmin,e)}let pass=[0,0,0];for(let k=0;k<16;k++){
let r=stat[k],ar=rows.find(x=>x.M===M&&x.K===k),n=r.P.length;census+=r.count;check(r.count===ar.count&&r.min===ar.min&&r.qmin===ar.qmin&&n===ar.n,"census");check(r.qmin>=-20,"Q floor");if(!n){pass[0]++;pass[1]++;pass[2]++;continue}
check(eq(r.P.map(JSON.stringify).sort(),ar.P.map(JSON.stringify).sort()),"P set");r.P=ar.P;let V=mat(n,()=>0),Q=new Map,acts=0;
for(let i=0;i<n;i++){let [a,b]=r.P[i];for(let x of occ(a))for(let y of occ(b))for(let dx=0;dx<4;dx++)for(let dy=0;dy<4;dy++){let u=4*(((x>>2)+dx)&3)+(((x&3)+dy)&3),v=4*(((y>>2)-dx)&3)+(((y&3)-dy)&3),a1=move(a,x,u),b1=move(b,y,v);if(!a1||!b1)continue;acts++;let [aa,s]=a1,[bb,t]=b1;check(K(aa,bb)===k,"momentum");let p=r.P.findIndex(z=>z[0]===aa&&z[1]===bb);if(p>=0)V[p][i]+=s*t;else{let id=key(aa,bb),d=320*(en[aa]+en[bb])+6573;check(d>0,"den");if(!Q.has(id))Q.set(id,[d,Array(n).fill(0)]);Q.get(id)[1][i]+=s*t}}}
let B=bank.find(x=>x.M===M&&x.K===k).cells,old=new Map(B.map(([id,d,a])=>[id,[+d,a]]));check(old.size===Q.size,"child count");let S=mat(n,()=>zero),nl=0;
for(let [id,[d,a]] of Q){let v=a.map((x,i)=>[i,String(x)]).filter(z=>z[1]!=="0");check(eq(old.get(id),[d,v]),"child exact");nl+=v.length;for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(a[i]&&a[j])S[i][j]=add(S[i][j],f(1849*a[i]*a[j],320*d))}
check(acts===ar.acts&&nl===ar.links&&eq(V.map(r=>r.map(String)),ar.V)&&eq(ms(S),ar.S),"bank");actions+=acts;children+=Q.size;links+=nl;
let D=mat(n,(i,j)=>f(43*V[i][j],320)),Mm=mat(n,(i,j)=>add(D[i][j],f(i===j?43:0,320))),A=mat(n,(i,j)=>add(Mm[i][j],S[i][j])),I=inv(A),Z=prod(prod(Mm,I),Mm),C0=mat(n,(i,j)=>sub(add(D[i][j],f(i===j?320*r.P[i][2]+6573:0,320)),S[i][j])),C1=mat(n,(i,j)=>add(Z[i][j],f(i===j?320*r.P[i][2]+6573-43:0,320)));
for(let [name,X] of Object.entries({Mmat:Mm,A,invA:I,old:C0,newC:C1}))check(eq(ms(X),ar[name]),"matrix "+name);
let p0=syl(C0),p1=syl(C1),pM=syl(Mm),pA=syl(A);check(p0.pass===ar.weighted&&p1.pass===ar.positive&&pM.pass&&pA.pass,"Sylvester");if(p0.pass)pass[1]++;if(p1.pass)pass[2]++;out.push({M,K:k,n,p0,p1,pM,pA})
}counts.push(pass)}
return {census,actions,children,links,counts,out}}

function graph(){const C=[1,0,-1,0],S=[0,1,0,-1],phase=(k,r)=>(((k>>2)*(r>>2)+(k&3)*(r&3))&3),neigh=r=>[4*(((r>>2)+1)&3)+(r&3),4*(((r>>2)+3)&3)+(r&3),4*(r>>2)+(((r&3)+1)&3),4*(r>>2)+(((r&3)+3)&3)],edges=new Set;let eigen=0,orth=0;for(let r=0;r<16;r++)for(let s of neigh(r))edges.add(Math.min(r,s)+":"+Math.max(r,s));for(let k=0;k<16;k++)for(let r=0;r<16;r++){let e=-2*(C[k>>2]+C[k&3]),p=phase(k,r),a=0,b=0;for(let s of neigh(r)){a-=C[phase(k,s)];b-=S[phase(k,s)]}if(a!==e*C[p]||b!==e*S[p])throw Error("graph");eigen++}for(let k=0;k<16;k++)for(let l=0;l<16;l++){let a=0,b=0;for(let r=0;r<16;r++){let p=(phase(k,r)-phase(l,r))&3;a+=C[p];b+=S[p]}if(a!==(k===l?16:0)||b)throw Error("orth");orth++}return {edges:edges.size,eigen,orth,slaterMask:1+2+8+16+4096,upper:"-1321/64",E:"-6573/320",margin:"1/10"}}
if(typeof module!=='undefined')module.exports={peer,graph};
