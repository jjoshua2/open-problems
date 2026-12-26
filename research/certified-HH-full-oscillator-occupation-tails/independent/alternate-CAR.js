function controls(author){
const A=(b,m)=>{if(!b)throw Error(m||"control")},n=64,Z=()=>Array.from({length:n},()=>Array(n).fill(0n)),I=Z();for(let i=0;i<n;i++)I[i][i]=1n;
function car(mask,k,create){let a=Array.from({length:6},(_,i)=>i).filter(i=>(mask>>i)&1),j=a.filter(i=>i<k).length;if(create===a.includes(k))return null;if(create)a.splice(j,0,k);else a.splice(j,1);return[a.reduce((x,i)=>x+(1<<i),0),j%2?-1n:1n]}
function hop(mask,a,b){let x=car(mask,b,false);if(!x)return null;let y=car(x[0],a,true);return y?[y[0],x[1]*y[1]]:null}
const tr=M=>M.map((r,i)=>r.map((v,j)=>M[j][i])),prod=(M,N)=>{let R=Z();for(let i=0;i<n;i++)for(let k=0;k<n;k++)if(M[i][k])for(let j=0;j<n;j++)if(N[k][j])R[i][j]+=M[i][k]*N[k][j];return R},sub=(M,N)=>M.map((r,i)=>r.map((v,j)=>v-N[i][j])),scale=(M,x)=>M.map(r=>r.map(v=>v*x)),eq=(M,N)=>M.every((r,i)=>r.every((v,j)=>v===N[i][j])),occ=s=>BigInt((s&1)+((s>>1)&1)),ad=M=>M.map((r,i)=>r.map((x,j)=>x*(occ(i)-occ(j))));
let checks=[];for(let z of [1,2])for(let signs of z===1?[[-1],[1]]:[[-1,-1],[-1,1],[1,1]]){let K=Z();for(let s=0;s<n;s++)for(let j=1;j<=z;j++)for(let spin=0;spin<2;spin++)for(let [a,b] of [[spin,2*j+spin],[2*j+spin,spin]]){let h=hop(s,a,b);if(h)K[h[0]][s]+=BigInt(signs[j-1])*h[1]}
A(eq(K,tr(K)));let C=scale(ad(K),-1n),D=ad(C),M=C;for(let k=0;k<=16;k++){A(eq(M,k%2?D:C));M=ad(M)}
for(let X of [C,D]){let G=prod(tr(X),X),q=prod(prod(G,sub(G,scale(I,BigInt(z)))),sub(G,scale(I,BigInt(4*z))));A(eq(q,Z()),"Gram polynomial")}
checks.push({z,signs,nested:17,polynomials:2});}
function choose(n,k){let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r}
let exact=0;for(let m=1;m<=16;m++)for(let k=0;k<m;k++){let a=0n;for(let j=k;j<m;j++)a+=choose(j,k);A(a===choose(m,k+1));exact++}
let totals=0;for(let r of author.rows)for(let [list,k] of [[r.total,16],[r.bareTotal,32]])for(let x of list){let num=BigInt(k*r.N)**BigInt(x.m),den=25n**BigInt(x.m);for(let j=0;j<x.m;j++)den*=BigInt(x.k-j);A(BigInt(x.upper)*den>=num*BigInt(author.scale));totals++}
return {checks,exactNormalOrder:exact,totalProducts:totals};
}
