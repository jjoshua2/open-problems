console.log(JSON.stringify((()=>{// literal integer full CAR controls, independent of oscillator trace analytic proof
const assert=(x,m)=>{if(!x)throw Error(m)};
function run(order){
 let n=1<<order.flat().length,basis=Array.from({length:n},(_,i)=>i);
 const zm=()=>Array.from({length:n},()=>Array(n).fill(0n)), add=(a,b)=>a.map((r,i)=>r.map((x,j)=>x+b[i][j])), sc=(a,k)=>a.map(r=>r.map(x=>x*k)),mul=(a,b)=>{let c=zm();for(let i=0;i<n;i++)for(let k=0;k<n;k++)if(a[i][k])for(let j=0;j<n;j++)if(b[k][j])c[i][j]+=a[i][k]*b[k][j];return c}, adj=a=>a[0].map((_,i)=>a.map(r=>r[i])), eq=(a,b)=>a.every((r,i)=>r.every((x,j)=>x===b[i][j])), tr=a=>a.reduce((s,r,i)=>s+r[i],0n), diag=f=>basis.map((x,i)=>basis.map((_,j)=>i===j?BigInt(f(x)):0n)), I=diag(()=>1), comm=(a,b)=>add(mul(a,b),sc(mul(b,a),-1n));
 const occ=(x,i,s)=>(x>>order[i][s])&1, count=(x,i)=>occ(x,i,0)+occ(x,i,1), d=(x)=>order.reduce((s,_,i)=>s+(count(x,i)===2?1:0),0), mask=x=>order.reduce((s,_,i)=>s|(count(x,i)!==1?1<<i:0),0);
 let aa=order.map(os=>os.map(o=>{let A=zm();for(let j=0;j<n;j++)if((j>>o)&1){let p=(j&((1<<o)-1)).toString(2).replaceAll("0","").length;A[j^(1<<o)][j]=p%2?-1n:1n}return A}));
 let i=0,j=order.length-1,B=zm();for(let s=0;s<2;s++){let a=mul(adj(aa[i][s]),aa[j][s]);B=add(B,add(a,adj(a)))}
 let Ksame=B.map((r,x)=>r.map((a,y)=>d(x)===d(y)?a:0n)), C=add(B,sc(Ksame,-1n)),D=diag(d), checks=0;
 assert(eq(mul(mul(C,C),C),sc(C,4n)),'cross cube norm <=2');
 assert(eq(comm(D,comm(sc(B,-1n),D)),C),'uniform D fsum');
 assert(eq(comm(D,Ksame),zm()),'preserves D');
 for(let y=0;y<n;y++){let seen=new Set;for(let x=0;x<n;x++)if(Ksame[x][y]){
  assert(Ksame[x][y]===1n||Ksame[x][y]===-1n,'single sign');
  assert((mask(x)^mask(y))===((1<<i)|(1<<j)),'one defect swap');
  assert(!seen.has(mask(x)),'unique fiber move');seen.add(mask(x));checks++}}
 let spectra=[];
 if(order.length===2){
  let N=diag(x=>count(x,0)+count(x,1)),twiceCentered=add(sc(D,2n),add(sc(N,-1n),sc(I,2n)));
  for(let u of [2n,4n,8n])for(let tau of [1n,2n,3n]){
   let H=add(sc(B,-tau),sc(twiceCentered,u/2n)),P=I,R0=2n,R1=u,r=R0;
   for(let k=0;k<=16;k++){
    let K=BigInt(k);if(k===0)r=2n;else if(k===1)r=u;else{r=u*R1+4n*tau*tau*R0;R0=R1;R1=r}
    let e=3n*u**K+(k===0?3n:0n)+4n*(u/2n+tau)**K+4n*(u/2n-tau)**K+r;
    assert(tr(P)===e,'dimer full trace moments');
    // complementary spin species sector traces at every power
    let ss=Array.from({length:9},()=>0n);for(let x=0;x<n;x++){let p=occ(x,0,0)+occ(x,1,0),q=occ(x,0,1)+occ(x,1,1);ss[3*p+q]+=P[x][x]}assert(ss.every((x,i)=>x===ss[8-i]),'PH sector');
    P=mul(P,H)
   }spectra.push({u:String(u),tau:String(tau),moments:17})
  }
 }
 return{order,n,maskMoves:checks,crossNorm2:true,fsum:true,spectra}
}
function jw(){const rows=[];for(let N of [4,6,8])for(let m=0;m<=N;m+=2){let X=Array.from({length:1<<N},(_,i)=>i).filter(x=>x.toString(2).replaceAll("0","").length===m),hits=0,badP=0;
for(let x of X)for(let i=0;i<N;i++){let j=(i+1)%N;if(((x>>i)^(x>>j))&1){let a=Math.min(i,j),b=Math.max(i,j),p=(x&(((1<<b)-1)^((1<<(a+1))-1))).toString(2).replaceAll("0","").length;let sign=p%2?-1:1,ap=i===N-1?-1:1;assert(sign*ap===1,'even JW AP');if(sign!==1)badP++;hits++}}rows.push({N,m,hops:hits,wrongPeriodicSigns:badP})}return rows}
function fibers(){const N=4,X=[];for(let x=0;x<256;x++){let u=0,d=0;for(let i=0;i<N;i++){u+=(x>>(2*i))&1;d+=(x>>(2*i+1))&1}if(u===2&&d===2)X.push(x)}
const count=(x,i)=>((x>>(2*i))&1)+((x>>(2*i+1))&1),D=x=>Array.from({length:N},(_,i)=>count(x,i)===2?1:0).reduce((a,b)=>a+b,0),mask=x=>Array.from({length:N},(_,i)=>count(x,i)!==1?1<<i:0).reduce((a,b)=>a|b,0);
function mat(n){return Array.from({length:n},()=>Array(n).fill(0n))}function mm(a,b){let c=mat(a.length);for(let i=0;i<a.length;i++)for(let j=0;j<a.length;j++)if(a[i][j])for(let k=0;k<a.length;k++)c[i][k]+=a[i][j]*b[j][k];return c}function diag(n){let a=mat(n);for(let i=0;i<n;i++)a[i][i]=1n;return a}function tr(a){return a.reduce((s,r,i)=>s+r[i],0n)}
let rows=[];for(let d=0;d<=2;d++){let V=X.filter(x=>D(x)===d),Q=[...new Set(V.map(mask))],g=V.length/Q.length,A=mat(V.length),B=mat(Q.length);
assert(Number.isInteger(g)&&Q.every(q=>V.filter(x=>mask(x)===q).length===g),'uniform fibers');
for(let [k,x] of V.entries())for(let i=0;i<N;i++){let j=(i+1)%N;for(let s=0;s<2;s++){let a=2*i+s,b=2*j+s;if(((x>>a)^(x>>b))&1){let y=x^(1<<a)^(1<<b),l=V.indexOf(y);if(l>=0){assert(mask(x)^mask(y),'defect swap');A[l][k]++}}}}
for(let [k,x] of Q.entries())for(let i=0;i<N;i++){let j=(i+1)%N;if(((x>>i)^(x>>j))&1){let y=x^(1<<i)^(1<<j);B[Q.indexOf(y)][k]++}}
let a=diag(V.length),b=diag(Q.length),checks=[];for(let k=0;k<=8;k++){assert(tr(a)<=BigInt(g)*tr(b),'closed fiber bound');checks.push([String(tr(a)),String(BigInt(g)*tr(b))]);a=mm(a,A);b=mm(b,B)}rows.push({d,labels:V.length,masks:Q.length,g,checks})}return rows}
return {jw:jw(),fibers:fibers(),literal:[run([[0,1],[2,3]]),run([[0,2],[1,3]]),run([[0,1],[2,3],[4,5]]),run([[0,3],[1,4],[2,5]])]};})()));
