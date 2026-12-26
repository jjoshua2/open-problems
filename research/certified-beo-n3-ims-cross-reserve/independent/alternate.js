const assert=(x,m)=>{if(!x)throw Error(m)};
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a};function Q(a,b=1n){a=BigInt(a);b=BigInt(b);assert(b!==0n,"den");if(b<0n)[a,b]=[-a,-b];let g=gcd(a,b);return[a/g,b/g]}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],sum=x=>x.reduce(add,Q(0)),mn=x=>x.reduce((a,b)=>cmp(a,b)<=0n?a:b),mx=x=>x.reduce((a,b)=>cmp(a,b)>=0n?a:b),fmt=x=>x.join("/"),P=x=>Q(...String(x).split("/")),eq=(a,b)=>cmp(a,typeof b==="string"?P(b):b)===0n;
function fact(n){assert(n>=0,"factorial");let r=1n;for(let i=2;i<=n;i++)r*=BigInt(i);return r}
const I=(n,z)=>div(Q(fact(n)),pow(z,n+1));
function pmul(a,b){let r=Array.from({length:a.length+b.length-1},()=>Q(0));for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)r[i+j]=add(r[i+j],mul(a[i],b[j]));return r}
const deriv=(p,a)=>p.map((x,i)=>sub(i+1<p.length?mul(Q(i+1),p[i+1]):Q(0),mul(a,x)));
const obj=(p,z)=>({p,z});
function product(a,b){return obj(pmul(a.p,b.p),add(a.z,b.z))}
function integ(a,n){return sum(a.p.map((x,i)=>x[0]===0n?Q(0):mul(x,I(i+n,a.z))))}
// incomplete gamma primitive inner lower limit 0; subtract upper tail exact polynomial
function tri(A,B,l){let ans=Q(0);for(let i=0;i<A.p.length;i++)for(let j=0;j<B.p.length;j++){if(!A.p[i][0]||!B.p[j][0])continue;
 let n=i+2+l,m=j+1-l;assert(m>=0,"radial allowed power");
 let tail=Q(0);for(let k=0;k<=n;k++)tail=add(tail,mul(div(pow(A.z,k),Q(fact(k))),I(m+k,add(A.z,B.z))));
 let z=mul(I(n,A.z),sub(I(m,B.z),tail));ans=add(ans,mul(mul(A.p[i],B.p[j]),z))
 }return ans}
const radial=(a,b,l)=>add(tri(a,b,l),tri(b,a,l));
const choose=(n,k)=>fact(n)/(fact(k)*fact(n-k));
const ZQ=Q(0),I1=Q(1),absq=x=>x[0]<0n?Q(-x[0],x[1]):x;
function moment(k){if(k.some(x=>x%2))return ZQ;let n=k.reduce((a,b)=>a+b,0)/2,r=I1;for(let x of k)for(let j=0;j<x/2;j++)r=mul(r,Q(2*j+1));for(let j=0;j<n;j++)r=div(r,Q(2*j+3));return r}
function triPower(A,B,p,q){
 let ans=ZQ;
 for(let i=0;i<A.p.length;i++)for(let j=0;j<B.p.length;j++){if(!A.p[i][0]||!B.p[j][0])continue;let n=i+2+p,m=j+2+q;assert(n>=0&&m>=0,"valid distance radial powers");
  let t=ZQ;for(let k=0;k<=n;k++)t=add(t,mul(div(pow(A.z,k),Q(fact(k))),I(m+k,add(A.z,B.z))));
  ans=add(ans,mul(mul(A.p[i],B.p[j]),mul(I(n,A.z),sub(I(m,B.z),t))))
 }return ans
}
const zm=n=>Array.from({length:n},()=>Array.from({length:n},()=>Q(0)));
function LDL(H,strict=true){let n=H.length,L=zm(n),p=[];for(let i=0;i<n;i++){
 for(let j=0;j<i;j++){let x=H[i][j];for(let k=0;k<j;k++)x=sub(x,mul(mul(L[i][k],L[j][k]),p[k]));
  if(!p[j][0]){if(x[0])return {pass:false,index:j,sign:0};L[i][j]=ZQ}else L[i][j]=div(x,p[j])}
 let z=H[i][i];for(let k=0;k<i;k++)z=sub(z,mul(mul(L[i][k],L[i][k]),p[k]));
 if(cmp(z,ZQ)<0n||(strict&&!z[0]))return {pass:false,index:i,sign:z[0]<0n?-1:0};
 p.push(z);L[i][i]=I1
 }return {pass:true,L,p}
}
function invertD(H,G){let l=LDL(H);assert(l.pass,"D strict PD");let {L,p}=l,n=H.length,B=zm(n);
 for(let col=0;col<n;col++){let y=[],z=[],x=[];for(let i=0;i<n;i++){let a=i===col?G[col]:ZQ;for(let j=0;j<i;j++)a=sub(a,mul(L[i][j],y[j]));y.push(a);z.push(div(a,p[i]))}
  for(let i=n-1;i>=0;i--){let a=z[i];for(let j=i+1;j<n;j++)a=sub(a,mul(L[j][i],x[j]));x[i]=a}
  for(let i=0;i<n;i++)B[i][col]=x[i]
 }return {B,p}
}

function legPol(){let p=[[I1],[ZQ,I1]];for(let l=1;l<4;l++){let a=Array.from({length:l+2},()=>ZQ);for(let k=0;k<p[l].length;k++)a[k+1]=add(a[k+1],mul(Q(2*l+1,l+1),p[l][k]));for(let k=0;k<p[l-1].length;k++)a[k]=sub(a[k],mul(Q(l,l+1),p[l-1][k]));p.push(a)}return p}
function distanceCoefficients4(){
 let poly=legPol(),out=[];
 for(let l=0;l<=4;l++){let map=new Map;
  for(let k=0;k<=l;k++)for(let j=0;j<=k;j++)for(let b=0;b<=k-j;b++)for(let i=1;i<=2*j+3;i+=2){
   let rp=2*b+i-k-1,sp=k+2-2*b-i,v=mul(poly[l][k],Q(BigInt(2*l+1)*choose(k,j)*choose(k-j,b)*choose(2*j+3,i)*(j%2?-2n:2n),BigInt(2*j+3)*(2n**BigInt(k+1))));
   let key=rp+","+sp;map.set(key,add(map.get(key)||ZQ,v));
  }
  out.push([...map.entries()].filter(([k,v])=>v[0]!==0n).map(([k,v])=>({powers:k.split(",").map(Number),c:v})).sort((a,b)=>a.powers[0]-b.powers[0]));
 }
 assert(out.every((r,l)=>r.length===2&&r[0].powers.join(',')===[l,1-l].join(',')&&eq(r[0].c,Q(-1,2*l-1))&&r[1].powers.join(',')===[l+2,-l-1].join(',')&&eq(r[1].c,Q(1,2*l+3))),"direct distance substitution through l4");
 return out
}
function pairData3(author,old){
 let coef=distanceCoefficients4(),leg=legPol(),R0=[obj([Q(1)],Q(1)),obj([Q(2),Q(-1)],Q(1,2)),obj([ZQ,Q(1)],Q(1,2)),obj([Q(27),Q(-18),Q(2)],Q(1,3)),obj([ZQ,Q(6),Q(-1)],Q(1,3)),obj([ZQ,ZQ,I1],Q(1,3))];
 const e0=[0,0,0],e=i=>Array.from({length:3},(_,k)=>i===k?1:0),plus=(a,b)=>a.map((x,i)=>x+b[i]),m=(k,c=1)=>[k,Q(c)];
 let a0=[m(e0)],p=[0,1,2].map(i=>[m(e(i))]),d=[[m([1,1,0])],[m([1,0,1])],[m([0,1,1])],[m([2,0,0]),m([0,2,0],-1)],[m([0,0,2],2),m([2,0,0],-1),m([0,2,0],-1)]],
 types=[0,1,2,2,2,3,4,4,4,5,5,5,5,5],R=types.map(i=>R0[i]),angular=[a0,a0,...p,a0,...p,...d];
 // independent orbital proof radial Schr equation: r²P''+2rP'−l(l+1)P +2rP−r² P/n² =0 for actual exponential derivatives (sign corrected below).
 // H f=−(1/2)(f''+2f'/r−l(l+1)f/r²)−f/r
 let n0=[1,2,2,3,3,3],l0=[0,0,1,0,1,2];for(let t=0;t<6;t++){let {p,z}=R0[t],dp=deriv(p,z),ddp=deriv(dp,z);for(let k=0;k<p.length+2;k++){let a=ZQ;if(k>=2&&k-2<p.length)a=add(a,sub(ddp[k-2],mul(Q(1,n0[t]**2),p[k-2])));if(k>=1&&k-1<p.length)a=add(a,mul(Q(2),add(dp[k-1],p[k-1])));if(k<p.length)a=sub(a,mul(Q(l0[t]*(l0[t]+1)),p[k]));assert(!a[0],"hydrogenic radial "+t+" "+k)}}
 const prodA=(a,b)=>a.flatMap(([x,c])=>b.map(([y,f])=>[plus(x,y),mul(c,f)]));
 const feat=(a,k)=>sum(a.map(([x,c])=>mul(c,moment(plus(x,k)))));
 let N=14,norm=R.map((r,i)=>mul(integ(product(r,r),2),feat(prodA(angular[i],angular[i]),e0)));
 assert(norm.every((x,i)=>eq(x,author.norm[i])),"all14 norms");for(let i=0;i<N;i++)for(let j=0;j<i;j++)assert(!mul(integ(product(R[i],R[j]),2),feat(prodA(angular[i],angular[j]),e0))[0],"all98 orthogonal"); 
 // Dot powers computed as ordered Cartesian sequences, no multinomial coefficient.
 let lists=[[e0]];for(let k=1;k<=4;k++)lists.push(lists[k-1].flatMap(x=>[0,1,2].map(j=>plus(x,e(j)))));
 let features=new Map;for(let i=0;i<N;i++)for(let j=i;j<N;j++){let a=prodA(angular[i],angular[j]);features.set(i*N+j,lists.map(l=>l.map(x=>feat(a,x))))}
 const fkey=(i,j)=>Math.min(i,j)*N+Math.max(i,j),cacheA=new Map,cacheR=new Map;
 function angle(i,k,j,m){let a=fkey(i,k),b=fkey(j,m),key=[a,b].sort((x,y)=>x-y).join(',');if(cacheA.has(key))return cacheA.get(key);let f=features.get(a),g=features.get(b),powers=f.map((x,l)=>sum(x.map((v,t)=>mul(v,g[l][t]))));let z=leg.map(p=>sum(p.map((c,l)=>mul(c,powers[l]))));cacheA.set(key,z);return z}
 function rad(i,k,j,m,l){let a=[types[i],types[k]].sort().join(','),b=[types[j],types[m]].sort().join(','),key=[a,b].sort().join(':')+':'+l;if(cacheR.has(key))return cacheR.get(key);let v=ZQ,A=product(R[i],R[k]),B=product(R[j],R[m]);for(let x of coef[l]){let [p,q]=x.powers;v=add(v,mul(x.c,add(triPower(A,B,p,q),triPower(B,A,p,q))))}cacheR.set(key,v);return v}
 let basis=Array.from({length:N*N},(_,i)=>[Math.floor(i/N),i%N]),G=basis.map(([i,j])=>mul(norm[i],norm[j])),H=zm(N*N);let nonzero=0;
 for(let [x,[i,j]] of basis.entries())for(let [y,[k,m]] of basis.entries()){if(y>x)break;let a=angle(i,k,j,m),v=ZQ;for(let l=0;l<=4;l++)if(a[l][0])v=add(v,mul(a[l],rad(i,k,j,m,l)));H[x][y]=H[y][x]=v;}
 for(let i=0;i<N*N;i++)for(let j=0;j<N*N;j++){assert(eq(H[i][j],author.D[i][j]),"pair D "+i+" "+j);if(H[i][j][0])nonzero++;let sw=x=>N*(x%N)+Math.floor(x/N);assert(eq(H[i][j],H[sw(i)][sw(j)]),"swap")}
 assert(G.every((x,i)=>eq(x,author.G[i])),"metric");
 let ix=basis.map(([i,j],k)=>i<5&&j<5?k:-1).filter(k=>k>=0);for(let i=0;i<25;i++)for(let j=0;j<25;j++)assert(eq(H[ix[i]][ix[j]],old.H[i][j]),"old independently audited pair");
 return {norm,G,H,basis,coef,ix,nonzero,cacheR:cacheR.size,cacheA:cacheA.size}
}

function sqrtInteger(n){assert(n>=0n,"sqrt");let lo=0n,hi=1n;while(hi*hi<=n)hi*=2n;while(hi-lo>1n){let m=(hi+lo)>>1n;if(m*m<=n)lo=m;else hi=m}assert(lo*lo<=n&&(lo+1n)**2n>n,"sqrt guard");return lo}
function bound3(D,author){
 const n=D.basis.length,ix=D.ix,cat=D.basis.map(x=>x.filter(i=>i>=5).length),t=[I1,P(author.t1),P(author.t2)],W=D.G.map((g,i)=>mul(t[cat[i]],Q(sqrtInteger(10n**24n*g[1]/g[0]))));
 let shift=Array(n).fill(ZQ),pairs=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(cat[i]===0&&cat[j]===0)continue;let a=absq(D.H[i][j]);if(!a[0])continue;let a1=mul(a,div(W[j],W[i])),a2=mul(a,div(W[i],W[j]));assert(a1[0]>0n&&a2[0]>0n&&eq(mul(a1,a2),mul(a,a)),"rank-one erased pair");shift[i]=add(shift[i],a1);shift[j]=add(shift[j],a2);pairs++}
 let dig=D.H.map((r,i)=>add(r[i],shift[i])),H=ix.map(i=>ix.map(j=>i===j?dig[i]:D.H[i][j])),G=ix.map(i=>D.G[i]);
 // Dhat inverse on core with exact rational LDL + triangular solution. All other classes diagonal.
 let {B,p}=invertD(H,G),Q1=Array(5).fill(null),q2=null,qa=null;
 for(let i=0;i<n;i++)if(cat[i]){let c=div(D.G[i],dig[i]);assert(cmp(c,ZQ)>0n,"positive inverse diagonal");if(cat[i]===1){let j=D.basis[i].find(i=>i<5);Q1[j]=Q1[j]===null?c:mn([Q1[j],c]);qa=qa===null?c:mn([qa,c])}else q2=q2===null?c:mn([q2,c])}
 for(let i=0;i<25;i++)for(let j=0;j<25;j++)assert(eq(sum(H[i].map((v,k)=>mul(v,B[k][j]))),i===j?G[i]:ZQ),"DB=G");
 for(let [xs,ys] of [[W,author.weights],[shift,author.shifts],[dig,author.diag],[Q1,author.Q1],[[ZQ,qa,q2],author.Q]])assert(xs.every((x,i)=>eq(x,ys[i])),"bound arrays");
 assert(B.every((r,i)=>r.every((v,j)=>eq(v,author.B[i][j]))),"all coordinate inverse");
 return {norm:D.norm.slice(0,5),B,Q1,Q2:q2,uniform:qa,p,shift,W,dig,pairs}
}
function matrixCore(P,Z,up,dn,uniform=false){
 const pop=m=>m.toString(2).replaceAll("0","").length,spin=i=>i<5?0:1,sp=i=>i%5;
 const ps=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)ps.push([i,j]);
 const pairMat=ps.map(([i,j])=>ps.map(([k,l])=>{
  let b=ZQ;if(spin(i)===spin(k)&&spin(j)===spin(l))b=add(b,P.B[5*sp(i)+sp(j)][5*sp(k)+sp(l)]);
  if(spin(i)===spin(l)&&spin(j)===spin(k))b=sub(b,P.B[5*sp(i)+sp(j)][5*sp(l)+sp(k)]);
  return mul(Q(Z),b)}));
 const pmIndex=new Map(ps.map((x,i)=>[x.join(','),i]));let blocks=[];
 for(let u=0;u<=Math.min(5,up);u++)for(let d=0;d<=Math.min(5,dn);d++){
 let masks=Array.from({length:1024},(_,i)=>i).filter(m=>pop(m&31)===u&&pop(m>>5)===d),index=new Map(masks.map((m,i)=>[m,i])),occ=masks.map(m=>Array.from({length:10},(_,i)=>i).filter(i=>(m>>i)&1)),G=occ.map(o=>o.map(i=>P.norm[sp(i)]).reduce(mul,I1)),H=zm(masks.length);
 // independent enumeration by total n3 count, then explicitly check feasible species split.
 let feasible=[];for(let n=0;n<=up+dn-u-d;n++){let a=Math.max(0,n-Math.min(9,dn-d)),b=Math.min(n,9,up-u);if(a<=b)feasible.push(n)}
 assert(feasible.length>0,"exterior feasibility");
 for(let [col,a] of occ.entries()){
  let q1=uniform?mul(Q(a.length),P.uniform):sum(a.map(i=>P.Q1[sp(i)]));
  let outside=ZQ;
  H[col][col]=add(outside,sum(a.map(i=>Q(-Z*Z,sp(i)===0?2:8))));
  for(let p=0;p<a.length;p++)for(let q=p+1;q<a.length;q++){let k=a[p],l=a[q],b=a.filter((_,i)=>i!==p&&i!==q),sg=(p+q-1)%2?-1:1,kk=pmIndex.get([k,l].join(','));
   for(let [ii,[i,j]] of ps.entries()){let z=pairMat[ii][kk];if(!z[0]||b.includes(i)||b.includes(j))continue;let m=[i,j,...b].reduce((s,v)=>s|(1<<v),0),row=index.get(m);assert(row!==undefined,"species preserved");
   let s=b.filter(x=>x<i).length+b.filter(x=>x<j).length;H[row][col]=add(H[row][col],mul(Q(s%2?-sg:sg),z))
   }
  }
 }
 let metric=H.map((r,i)=>r.map(x=>mul(G[i],x)));assert(metric.every((r,i)=>r.every((x,j)=>eq(x,metric[j][i]))),"Fock metric symmetry");
 let W=G.map(g=>sqrtInteger((10n**24n)*g[1]/g[0]));assert(W.every(w=>w>0n),"Gersh weights");
 let ge=mn(H.map((r,i)=>sub(r[i],sum(r.map((x,j)=>i===j?ZQ:mul(absq(x),Q(W[j],W[i])))))));
 blocks.push({u,d,dim:H.length,G,H,metric,ge,masks,feasible})
 }return blocks
}
function ceilq(x){return -floorq(Q(-x[0],x[1]))}function floorq(x){let [a,b]=x,r=a/b;if(a<0n&&a%b!==0n)r--;assert(r*b<=a&&(r+1n)*b>a,"true floor");return r}
function integerCert(A){let n=A.length,M=A.map(r=>r.slice()); // reverse index exact Bareiss independently by full symmetric update.
 let last=1n,p=[];
 for(let k=0;k<n;k++){let pivot=M[k][k];if(pivot<=0n)return {pass:false,idx:k,sign:pivot<0n?-1:0,pivots:p.length};
  p.push(pivot.toString().length);
  for(let i=k+1;i<n;i++)for(let j=i;j<n;j++){let a=M[i][j]*pivot-M[i][k]*M[k][j];assert(a%last===0n,"integer exact division");M[i][j]=M[j][i]=a/last}last=pivot;
 }return {pass:true,pivots:p}
}
function certify3(blocks,target,auth){
 let T=P(target),cert=[];assert(blocks.length===auth.length,"all sector blocks");
 for(let [k,b] of blocks.entries()){let a=auth[k],{dim,G,H,metric,ge}=b;
  let dmin=mn(H.map((r,i)=>r[i]));assert(a.u===b.u&&a.d===b.d&&a.dim===dim&&eq(ge,a.gersh)&&eq(dmin,a.diagMin),"same block, Gersh, diag "+target+" "+b.u+","+b.d+" "+fmt(ge)+" vs "+a.gersh);
  let check={u:b.u,d:b.d,dim,gersh:fmt(ge),diagMin:fmt(dmin),diagBelowTarget:cmp(dmin,T)<0n,pass:false,method:cmp(ge,T)>=0n?'gershgorin':'outward component reversed Bareiss'};
  assert(check.diagBelowTarget===a.diagBelowTarget,"negative diagonal flag");
  if(cmp(ge,T)>=0n){check.pass=true;assert(a.method==='gershgorin',"Gersh method")}else{
   let K=metric.map((r,i)=>r.map((x,j)=>{let z=mul(Q(10n**12n),i===j?sub(x,mul(G[i],T)):x),t=floorq(z);return t-(i===j?BigInt(dim):0n)}));
   assert(K.every((r,i)=>r.every((v,j)=>v===K[j][i])),"rounded symmetric");
   // connected components of integer K, reverse within each. Every diag reserve is full dim, not comp dim.
   let seen=new Set,comps=[];for(let i=0;i<dim;i++)if(!seen.has(i)){let c=[i];seen.add(i);for(let j=0;j<c.length;j++)for(let l=0;l<dim;l++)if(l!==c[j]&&K[c[j]][l]&&!seen.has(l)){c.push(l);seen.add(l)}comps.push(c.sort((a,b)=>b-a))}
   let ci=comps.map(c=>integerCert(c.map(i=>c.map(j=>K[i][j]))));check.pass=ci.every(x=>x.pass);check.components=comps.map(c=>c.length);check.results=ci;
   assert(a.method==='outward-rounded integer LDL',"LDL method");
   if(check.pass)assert(ci.reduce((s,x)=>s+x.pivots.length,0)===dim,"all positive pivots");
  }
  assert(check.pass===a.pass,"same pass state "+target+" "+b.u+","+b.d);
  if(check.diagBelowTarget){let i=H.findIndex((r,i)=>cmp(r[i],T)<0n);check.witness={mask:b.masks[i],diagonal:fmt(H[i][i])}}
  cert.push(check)
 }return cert
}
function verify3(D,authors,rows,neg){
 let bs=authors.map(a=>bound3(D,a)),rs=[],bmap=new Map;
 for(let [i,a] of [...rows,...neg].entries()){let k=i<rows.length?a.k:[2,2,0,1][i-rows.length],uniform=i>=rows.length,key=[k,a.Z,a.nu,a.nd,uniform].join(',');
 let b=bmap.get(key);if(!b){b=matrix3(bs[k],a.Z,a.nu,a.nd,uniform);bmap.set(key,b)}
 let cert=certify3(b,a.target,a.blocks);assert(cert.every(c=>c.pass)===a.pass,"row pass");rs.push({id:a.id??'negative-'+(i-rows.length),Z:a.Z,nu:a.nu,nd:a.nd,target:a.target,uniform,pass:a.pass,cert})
 }return {bounds:bs.map(b=>({B:b.B.map(r=>r.map(fmt)),Q1:b.Q1.map(fmt),Q2:fmt(b.Q2),uniform:fmt(b.uniform),p:b.p.map(fmt),erasedPairs:b.pairs})),rows:rs}
}

function coreReplay(cores,prior,norms){let out=[];for(let [k,a] of cores.entries()){let b=prior[k===0?0:2],data={norm:norms.slice(0,5).map(P),B:b.B.map(r=>r.map(P)),Q1:b.Q1.map(P),Q2:P(b.Q2),uniform:P(b.uniform)};
 let bs=matrixCore(data,a.Z,5,5,true),cert=[];for(let [i,x] of bs.entries()){let y=a.blocks[i];assert(y.target===fmt(P(a.targets[x.u+','+x.d])),'target');cert.push(...certify3([x],y.target,[y]))}
 assert(cert.every(x=>x.pass),'all core');out.push({Z:a.Z,cert})
 }return out}

function radiusProof(){
 let R=[obj([I1],I1),obj([Q(2),Q(-1)],Q(1,2)),...Array.from({length:3},()=>obj([ZQ,I1],Q(1,2)))],a=i=>Array.from({length:3},(_,k)=>i===k+2?1:0);
 let norm=R.map((r,i)=>mul(integ(product(r,r),2),moment(a(i).map(v=>2*v)))),C=zm(5);
 for(let i=0;i<5;i++)for(let j=0;j<5;j++)C[i][j]=mul(integ(product(R[i],R[j]),3),moment(a(i).map((v,k)=>v+a(j)[k])));
 let M=C.map((r,i)=>r.map((v,j)=>i===j?sub(mul(Q(61,10),norm[i]),v):Q(-v[0],v[1]))),l=LDL(M);
 assert(l.pass,"radius strict metric PSD");let d=C.map((r,i)=>div(r[i],norm[i]));assert(d.map(fmt).join(',')==="3/2,6/1,5/1,5/1,5/1","radius diag");assert(eq(C[0][1],Q(-64,81)),"cross 1s 2s");
 let offsq=div(mul(C[0][1],C[0][1]),mul(norm[0],norm[1]));assert(eq(offsq,Q(2048,6561)),"radius offsq");
 let poly=[0,0,0,0,1,-4,6,-4,1].map(Qi=>Q(Qi)),quo=Array(7).fill(ZQ);
 for(let i=8;i>=2;i--){quo[i-2]=poly[i];poly[i]=ZQ;poly[i-2]=sub(poly[i-2],quo[i-2])}assert(eq(poly[0],Q(-4))&&eq(poly[1],ZQ),"pi residual");let i=sum(quo.map((x,k)=>div(x,Q(k+1))));assert(eq(i,Q(22,7)),"pi upper integral");
 return {radius:C.map(r=>r.map(fmt)),norm:norm.map(fmt),diag:d.map(fmt),offsq:fmt(offsq),positivePivots:l.p.map(fmt),piQuotient:quo.map(fmt),piResidual:poly.slice(0,2).map(fmt),piPolynomialIntegral:fmt(i)}
}
function imsAlt(cores,prior,ims,negative){
 let tables=[],nTable=0,nCandidates=0;
 for(let [j,Z] of [4,8].entries()){
  let a=cores[j],p=prior[j===0?0:2],Q1=P(p.uniform),Q2=P(p.Q2);
  let T=[];for(let u=0;u<=7;u++){let row=[];for(let d=0;d<=5;d++){let a0=[];for(let n=0;n<=Math.min(5,u)+Math.min(5,d);n++){
   let cand=[];for(let i=0;i<=Math.min(5,u);i++){let k=n-i;if(k<0||k>Math.min(5,d))continue;
    // enumerate total n3 m, then check feasibility via interval for spin-up assignment
    for(let m=0;m<=u+d-n;m++){let jlo=Math.max(0,m-Math.min(9,d-k)),jhi=Math.min(m,9,u-i);if(jlo>jhi)continue;
      let ext=u+d-n-m,E=add(P(a.targets[i+','+k]),add(add(Q(-Z*Z*m,18),Q(-Z*Z*ext,32)),mul(Q(Z),add(mul(Q(n*m),Q1),mul(Q(m*(m-1)/2),Q2)))));cand.push({i,k,m,E,ext});
    }
   }
   let best=mn(cand.map(x=>x.E)),aut=ims.tables[j][u][d][n];
   assert(eq(best,aut.E)&&eq(best,negative.tables[j][u][d][n].E),"all regional minima");assert(cand.some(x=>x.i===aut.i&&x.k===aut.j&&x.m===aut.x+aut.y&&x.ext===aut.ext&&eq(x.E,aut.E)),"author min witness");assert(aut.x>=0&&aut.x<=Math.min(9,u-aut.i)&&aut.y>=0&&aut.y<=Math.min(9,d-aut.j),"witness species");
   a0.push(best);nTable++;nCandidates+=cand.length;
  }row.push(a0)}T.push(row)}tables.push(T)
 }
 let allRows=[],allAlloc=0,allCounts=0;
 for(let a of [...ims.rows,...negative.rows]){let R=P(a.R),c=P(a.c),w=P(a.w);
  let left=sub(c,w),right=sub(R,add(c,w));assert(cmp(left,ZQ)>0n&&cmp(right,ZQ)>0n&&cmp(w,ZQ)>0n,"positive support");
  let extA=div(Q(8),right),extB=div(Q(4),left),nuc=div(Q(32),R),loss=div(mul(Q(12,32),pow(Q(22,7),2)),pow(w,2)),g=div(I1,add(R,mul(Q(61,10),add(Q(1,4),Q(1,8)))));
  for(let [v,x] of [[extA,a.a],[extB,a.b],[nuc,a.nuc],[loss,a.loss],[g,a.g]])assert(eq(v,x),"geometry exact");
  let rows=[];
  // enumerate total number assigned to A first, then majority spin. Different order from author.
  for(let na=0;na<=12;na++)for(let u=0;u<=7;u++){let d=na-u;if(d<0||d>5)continue;let nb=12-na,T=tables[0][u][d],U=tables[1][7-u][5-d],base=sub(sub(sub(nuc,loss),mul(Q(na),extA)),mul(Q(nb),extB)),cand=[];
   for(let i=T.length-1;i>=0;i--)for(let j=U.length-1;j>=0;j--){let no=add(add(T[i],U[j]),base),yes=add(no,mul(Q(i*j),g));cand.push({i,j,no,yes});allCounts++}
   let best=mn(cand.map(x=>x.yes)),best0=mn(cand.map(x=>x.no)),au=a.row.find(x=>x.u===u&&x.d===d);assert(eq(best,au.best.E)&&eq(best0,au.best0.E),"all allocation minima");
   assert(cand.some(x=>x.i===au.best.i&&x.j===au.best.j&&eq(x.yes,au.best.E))&&cand.some(x=>x.i===au.best0.i&&x.j===au.best0.j&&eq(x.no,au.best0.E)),"allocation min witness");
   rows.push({u,d,best:fmt(best),best0:fmt(best0),candidates:cand.length});allAlloc++
  }
  assert(rows.length===48,"complete species allocations");let E=mn(rows.map(x=>P(x.best))),E0=mn(rows.map(x=>P(x.best0)));assert(eq(E,a.low.best.E)&&eq(E0,a.low0.best0.E),"global minima");
  let floor16=x=>floorq(mul(x,Q(1000000))),fd=floor16(E),fd0=floor16(E0);allRows.push({id:a.id,exact:fmt(E),noCrossExact:fmt(E0),totalFloor:fmt(Q(fd,1000000)),noCrossFloor:fmt(Q(fd0,1000000)),physicalFloor:fmt(Q(fd,12000000)),exactIncrease:fmt(sub(E,E0)),floorIncrease:fmt(Q(fd-fd0,1000000)),positiveCross:cmp(E,E0)>0n,rows})
 }
 return {radius:radiusProof(),tables:nTable,regionalCountCases:nCandidates,allocations:allAlloc,corePairCountCases:allCounts,rows:allRows}
}

if(typeof process!=='undefined'&&typeof require!=='undefined'){let f=require('fs'),arg=process.argv.slice(2);assert(arg.length===5,'five inputs');let [core,ims,negative,prior,pair]=arg.map(p=>JSON.parse(f.readFileSync(p,'utf8')));console.log(JSON.stringify({core:coreReplay(core,prior,pair.norm),ims:imsAlt(core,prior,ims,negative)},null,2))}
