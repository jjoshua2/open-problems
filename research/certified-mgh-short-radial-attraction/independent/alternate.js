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
 assert(norm.every((x,i)=>eq(x,author.norm[i])),"all14 norms");for(let i=0;i<N;i++)for(let j=0;j<i;j++)assert(!mul(integ(product(R[i],R[j]),2),feat(prodA(angular[i],angular[j]),e0))[0],"all91 orthogonal"); 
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
function matrixShift(P,Z,up,dn,uniform,gamma){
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
  H[col][col]=add(outside,sum(a.map(i=>add(Q(-Z*Z,sp(i)===0?2:8),gamma[sp(i)]))));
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


function shiftedReplay(cores,rad,p,norm){
 let B={norm:norm.slice(0,5).map(P),B:p.B.map(r=>r.map(P)),Q1:p.Q1.map(P),Q2:P(p.Q2),uniform:P(p.uniform)},out=[];
 for(let [i,a] of cores.entries()){let gamma=i<2?rad[i].core.map(P):Array(5).fill(ZQ),bs=matrixShift(B,a.Z,5,5,true,gamma),cert=[];for(let [j,x] of bs.entries()){let y=a.blocks[j];assert(eq(P(y.target),a.targets[x.u+','+x.d]),'target');cert.push(...certify3([x],y.target,[y]))}
 assert(cert.every(x=>x.pass),'all core');out.push({Z:a.Z,shift:i<2,cert})}return out
}
function radialAlternate(a){
 let Z=a.Z,other=a.other,R=P(a.R),s=P(a.s),eta=P(a.eta),delta=sub(R,s);assert(cmp(delta,ZQ)>0n&&cmp(eta,ZQ)>0n,'positive');
 let F=10n**64n,DS=10n**8n,oldF=10n**30n;
 const flo=(x)=>floorq(mul(x,Q(F))),cei=(x)=>-flo(Q(-x[0],x[1])),fl=(n,d)=>floorq(Q(n,d)),ce=(n,d)=>-fl(-n,d);
 let iv=[];for(let j=0;j<=160;j++){let r0=Q(j,4*Z),r1=j===160?null:Q(j+1,4*Z),d;
 if(r1&&cmp(r1,s)<=0n)d=sub(R,r1);else if(cmp(r0,s)<0n)d=delta;else{let u=add(pow(delta,2),sub(pow(r0,2),pow(s,2))),k=sqrtInteger(floorq(mul(u,Q(DS*DS))));assert(cmp(pow(Q(k,DS),2),u)<=0n&&cmp(pow(Q(k+1n,DS),2),u)>0n,'sqrt floor');d=mx([delta,Q(k,DS)])}
 assert(cmp(d,delta)>=0n,'delta');let V=add(eta,mul(Q(other),sub(div(I1,delta),div(I1,d))));assert(cmp(V,eta)>=0n&&cmp(V,add(eta,div(Q(other),delta)))<=0n,'positive V bounded');let inv=div(I1,V);assert(eq(inv,a.VInv[j]),'actual VInv');iv.push(inv)}
 let ecache=new Map;function expNeg(k,j){let key=fmt(k)+":"+j;if(ecache.has(key))return ecache.get(key);let x=mul(k,Q(j,4)),d=0;while(cmp(x,Q(1,8))>0n){x=div(x,Q(2));d++}
 let term=I1,v=I1;for(let n=1;n<=48;n++){term=div(mul(term,x),Q(n));v=add(v,term)}let next=div(mul(term,x),Q(49)),tail=div(next,sub(I1,div(x,Q(50))));
 let l=flo(v),u=cei(add(v,tail));while(d--){l=fl(l*l,F);u=ce(u*u,F)}let z=[fl(F*F,u),ce(F*F,l)];ecache.set(key,z);return z}
 const orb=[obj([I1],I1),obj([Q(2),Q(-1)],Q(1,2)),obj([ZQ,I1],Q(1,2)),obj([Q(27),Q(-18),Q(2)],Q(1,3)),obj([ZQ,Q(6),Q(-1)],Q(1,3)),obj([ZQ,ZQ,I1],Q(1,3))],ell=[0,0,1,0,1,2];
 let norm=orb.map(r=>integ(product(r,r),2));assert(norm.every((x,i)=>eq(x,a.norm[i])),'metric norm');for(let i=0;i<6;i++)for(let j=0;j<i;j++)if(ell[i]===ell[j])assert(!integ(product(orb[i],orb[j]),2)[0],'same l orthogonal');
 let tcache=new Map;function tail(k,n,j){if(j===161)return [0n,0n];let key=fmt(k)+":"+n+":"+j;if(tcache.has(key))return tcache.get(key);let x=Q(j,4),ex=expNeg(k,j),p=div(I1,k);for(let m=1;m<=n;m++)p=div(add(pow(x,m),mul(Q(m),p)),k);let t=[fl(p[0]*ex[0],p[1]),ce(p[0]*ex[1],p[1])];tcache.set(key,t);return t}
 function times([l,h],v){return v[0]>=0n?[fl(l*v[0],v[1]),ce(h*v[0],v[1])]:[fl(h*v[0],v[1]),ce(l*v[0],v[1])]}
 let mat=Array.from({length:6},()=>Array.from({length:6},()=>[0n,0n])),signTerms=0;
 for(let i=0;i<6;i++)for(let j=i;j<6;j++)if(ell[i]===ell[j]){let p=product(orb[i],orb[j]),L=0n,U=0n;for(let k=0;k<=160;k++){let l=0n,u=0n;for(let [n,c] of p.p.entries())if(c[0]){let x=tail(p.z,n+2,k),y=tail(p.z,n+2,k+1),raw=[x[0]-y[1],x[1]-y[0]];if(raw[0]<0n)raw[0]=0n;assert(raw[1]>=raw[0],'positive monomial');let t=times(raw,c);l+=t[0];u+=t[1];if(c[0]<0n)signTerms++}let t=times([l,u],iv[k]);L+=t[0];U+=t[1]}mat[i][j]=mat[j][i]=[L,U];}
 for(let i=0;i<6;i++)for(let j=0;j<6;j++){let [l,h]=a.mat[i][j].map(BigInt),[L,U]=mat[i][j];assert(l*F<=L*oldF&&h*F>=U*oldF,'narrower alternate')}
 let W=norm.map(g=>sqrtInteger(floorq(mul(Q(10n**24n),div(I1,g)))));assert(W.every((x,i)=>String(x)===a.weights[i]&&x>0n),'weights');
 function dhat(interval,scale){let dig=interval.map((r,i)=>Q(r[i][1],scale)),pairs=0;for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){let [l,h]=interval[i][j],t=Q(((l<0n?-l:l)>(h<0n?-h:h)?(l<0n?-l:l):(h<0n?-h:h)),scale);if(!t[0])continue;let di=mul(t,Q(W[j],W[i])),dj=mul(t,Q(W[i],W[j]));assert(eq(mul(di,dj),mul(t,t)),'rank-one reserve');dig[i]=add(dig[i],di);dig[j]=add(dig[j],dj);pairs++}return{dig,pairs}}
 let oldD=dhat(a.mat.map(r=>r.map(t=>t.map(BigInt))),oldF),newD=dhat(mat,F),gamma=oldD.dig.map((v,i)=>Q(floorq(mul(div(norm[i],v),Q(10n**12n))),10n**12n));assert(oldD.dig.every((x,i)=>eq(x,a.diag[i])&&cmp(x,newD.dig[i])>=0n),'Dhat');
 let altGamma=newD.dig.map((v,i)=>Q(floorq(mul(div(norm[i],v),Q(10n**12n))),10n**12n));assert(gamma.every((x,i)=>eq(x,a.gamma[i])&&eq(x,altGamma[i])&&x[0]>0n),'gamma');assert(eq(mn(gamma.slice(3)),a.n3)&&[0,1,2,2,2].every((j,i)=>eq(gamma[j],a.core[i])),'n3 & core');
 return {Z,other,eta:a.eta,signTerms,exCache:ecache.size,tailCache:tcache.size,pairs:oldD.pairs,gamma:gamma.map(fmt),VInvCount:iv.length,allMatrixIntervals:true}
}

function radialIMSAlt(spec,targets,eta,n3,data,prior){
 let Zs=[spec.Z1,spec.Z2],up=spec.up,dn=spec.dn,p1=P(prior.uniform),p2=P(prior.Q2),tables=[],nTable=0,nCases=0;
 for(let k=0;k<2;k++){let Z=Zs[k],T=[];for(let u=0;u<=up;u++){let r=[];for(let d=0;d<=dn;d++){let r0=[];for(let n=0;n<=Math.min(5,u)+Math.min(5,d);n++){
 let cand=[];for(let i=0;i<=Math.min(5,u);i++){let j=n-i;if(j<0||j>Math.min(5,d))continue;
 for(let m=0;m<=u+d-n;m++){let lo=Math.max(0,m-Math.min(9,d-j)),hi=Math.min(m,9,u-i);if(lo>hi)continue;let ext=u+d-n-m,E=add(P(targets[k][i+','+j]),add(add(Q(-Z*Z*m,18),Q(-Z*Z*ext,32)),add(mul(Q(Z),add(mul(Q(n*m),p1),mul(Q(m*(m-1)/2),p2))),mul(Q(m),P(n3[k])))));cand.push({i,j,m,ext,E})}}
 let E=mn(cand.map(x=>x.E)),a=data.tables[k][u][d][n];assert(eq(E,a.E)&&cand.some(x=>x.i===a.i&&x.j===a.j&&x.m===a.x+a.y&&x.ext===a.ext&&eq(x.E,a.E)),'all table and witness');assert(a.x>=0&&a.x<=Math.min(9,u-a.i)&&a.y>=0&&a.y<=Math.min(9,d-a.j),'count feasible');
 r0.push(E);nTable++;nCases+=cand.length
 }r.push(r0)}T.push(r)}tables.push(T)}
 let R=P(spec.R),c=P(spec.c),w=P(spec.w),left=sub(c,w),right=sub(R,add(c,w));assert(cmp(left,ZQ)>0n&&cmp(right,ZQ)>0n&&cmp(w,ZQ)>0n,'geometry');
 let a=div(Q(Zs[1]),right),b=div(Q(Zs[0]),left),nuc=div(Q(Zs[0]*Zs[1]),R),loss=div(mul(Q(up+dn,32),pow(Q(22,7),2)),pow(w,2)),g=div(I1,add(R,mul(Q(61,10),add(Q(1,Zs[0]),Q(1,Zs[1]))))),dataRow=data.rows[0];
 for(let [x,y] of [[a,dataRow.a],[b,dataRow.b],[nuc,dataRow.nuc],[loss,dataRow.loss],[g,dataRow.g]])assert(eq(x,y),'geometry exact');
 let rows=[],nPair=0;for(let na=0;na<=up+dn;na++)for(let u=0;u<=up;u++){let d=na-u;if(d<0||d>dn)continue;let nb=up+dn-na,T=tables[0][u][d],U=tables[1][up-u][dn-d],base=sub(sub(sub(nuc,loss),mul(Q(na),add(a,P(eta[0])))),mul(Q(nb),add(b,P(eta[1])))),cand=[];
 for(let i=T.length-1;i>=0;i--)for(let j=U.length-1;j>=0;j--){let no=add(add(T[i],U[j]),base),yes=add(no,mul(Q(i*j),g));cand.push({i,j,no,yes});nPair++}
 let E=mn(cand.map(x=>x.yes)),E0=mn(cand.map(x=>x.no)),au=dataRow.row.find(x=>x.u===u&&x.d===d);assert(eq(E,au.best.E)&&eq(E0,au.best0.E),'all allocation minima');assert(cand.some(x=>x.i===au.best.i&&x.j===au.best.j&&eq(x.yes,au.best.E))&&cand.some(x=>x.i===au.best0.i&&x.j===au.best0.j&&eq(x.no,au.best0.E)),'allocation witness');
 rows.push({u,d,E:fmt(E),E0:fmt(E0),candidates:cand.length})
 }assert(rows.length===(up+1)*(dn+1),'all allocations');let E=mn(rows.map(x=>P(x.E))),E0=mn(rows.map(x=>P(x.E0)));assert(eq(E,dataRow.low.best.E)&&eq(E0,dataRow.low0.best0.E),'global minima');
 return {eta,n3,nTable,nCases,allocations:rows.length,nPair,exact:fmt(E),noCross:fmt(E0),floor:fmt(Q(floorq(mul(E,Q(1000000))),1000000)),physical:fmt(Q(floorq(mul(E,Q(1000000))),1000000*13)),cross:fmt(sub(E,E0)),rows}
}
function alWitness(neg,rad,prior){let Zs=[13,1],up=7,dn=7,reg=[neg.regionA,neg.regionB],alloc=[{u:neg.allocation.u,d:neg.allocation.d},{u:up-neg.allocation.u,d:dn-neg.allocation.d}],B=prior.B.map(r=>r.map(P)),p1=P(prior.uniform),p2=P(prior.Q2),evals=[];
 for(let k=0;k<2;k++){let Z=Zs[k],a=reg[k],o=Array.from({length:10},(_,i)=>i).filter(i=>a.mask>>i&1);assert(o.filter(i=>i<5).length===a.i&&o.filter(i=>i>=5).length===a.j,'mask populations');let gamma=rad[k].core.map(P),E=sum(o.map(i=>add(Q(-Z*Z,i%5===0?2:8),gamma[i%5])));
 for(let i of o)for(let j of o)if(i<j){let l=(i%5)*5+j%5,v=B[l][l];if((i<5)===(j<5))v=sub(v,B[l][(j%5)*5+i%5]);E=add(E,mul(Q(Z),v))}
 let m=a.x+a.y,ext=alloc[k].u+alloc[k].d-o.length-m;assert(a.x>=0&&a.x<=Math.min(9,alloc[k].u-a.i)&&a.y>=0&&a.y<=Math.min(9,alloc[k].d-a.j)&&ext===a.ext,'witness count');
 E=add(E,add(add(Q(-Z*Z*m,18),Q(-Z*Z*ext,32)),add(mul(Q(Z),add(mul(Q(o.length*m),p1),mul(Q(m*(m-1)/2),p2))),mul(Q(m),P(rad[k].n3)))));assert(eq(E,a.E),'negative region exact');evals.push(E)}
 let R=P(neg.geometry.R),c=P(neg.geometry.c),w=P(neg.geometry.w),left=sub(c,w),right=sub(R,add(c,w)),a=div(Q(1),right),b=div(Q(13),left),nuc=div(Q(13),R),loss=div(mul(Q(14,32),pow(Q(22,7),2)),pow(w,2)),g=div(I1,add(R,mul(Q(61,10),add(Q(1,13),I1)))),na=alloc[0].u+alloc[0].d,nb=14-na;
 assert(reg[0].i+reg[0].j===neg.allocation.best.i&&reg[1].i+reg[1].j===neg.allocation.best.j,'core pair count');
 let E=add(add(add(evals[0],evals[1]),sub(sub(sub(nuc,loss),mul(Q(na),add(a,P(rad[0].eta)))),mul(Q(nb),add(b,P(rad[1].eta))))),mul(g,Q((reg[0].i+reg[0].j)*(reg[1].i+reg[1].j))));
 assert(eq(E,neg.ceiling)&&eq(E,neg.allocation.best.E),'ceiling exact');return {allocation:alloc,mask:reg.map(x=>x.mask),localExact:evals.map(fmt),ceiling:fmt(E)}
}
function main(rm,ra,shift,base,a,controls,n,prior,summary){
 let p=prior[0],spec={Z1:12,Z2:1,up:7,dn:6,R:a.rows[0].R,c:a.rows[0].c,w:a.rows[0].w};
 return {radial:[...rm,...ra].map(radialAlternate),core:shiftedReplay([...shift,...base],rm,p,summary.norm),IMS:{Mg:radialIMSAlt(spec,shift.map(x=>x.targets),rm.map(x=>x.eta),rm.map(x=>x.n3),a,p),controls:[radialIMSAlt(spec,base.map(x=>x.targets),["0/1","0/1"],["0/1","0/1"],controls[0],p),radialIMSAlt(spec,base.map(x=>x.targets),rm.map(x=>x.eta),["0/1","0/1"],controls[1],p)],Al:alWitness(n,ra,p)}}
}

if(typeof process!=='undefined'&&typeof require!=='undefined'){let fs=require('fs'),arg=process.argv.slice(2);assert(arg.length===9,'nine JSON input files');console.log(JSON.stringify(main(...arg.map(p=>JSON.parse(fs.readFileSync(p,'utf8')))),null,2))}
