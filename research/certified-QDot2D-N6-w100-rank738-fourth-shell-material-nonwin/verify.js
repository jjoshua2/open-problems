
function ints6(cap=3){
const gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b){[a,b]=[b,a%b]}return a},Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let g=gcd(a,b);return[a/g,b/g]},add=(a,b)=>Q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),sc=(a,b)=>Q(a[0]*BigInt(b),a[1]),zero=Q(0),fact=n=>{let z=1n;for(let i=2;i<=n;i++)z*=BigInt(i);return z},df=n=>{let z=1n;for(let i=n;i>=1;i-=2)z*=BigInt(i);return z},bin=(n,k)=>fact(n)/(fact(k)*fact(n-k));
let orb=[];for(let n=0;n<=cap;n++)for(let x=0;x<=n;x++)orb.push({x,y:n-x,n,N:(2n**BigInt(n)*fact(x)*fact(n-x)).toString()});let L=orb.length,herm=[[1n],[0n,2n]];
for(let n=2;n<=cap;n++){let p=Array(n+1).fill(0n);for(let j=0;j<herm[n-1].length;j++)p[j+1]+=2n*herm[n-1][j];for(let j=0;j<herm[n-2].length;j++)p[j]-=2n*BigInt(n-1)*herm[n-2][j];herm.push(p)}
let prod=(a,b)=>{let p=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)p[i+j]+=a[i]*b[j];return p};
let cond=(a,b)=>{let p=Array(a.length+b.length-1).fill(zero);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++){if(!a[i]||!b[j])continue;for(let k=0;k<=i;k++)for(let l=0;l<=j;l++){let m=i+j-k-l;if(m%2)continue;let v=a[i]*b[j]*bin(i,k)*bin(j,l)*(l%2?-1n:1n)*df(m-1);p[k+l]=add(p[k+l],Q(v,2n**BigInt(k+l+m)))}}return p};
let pol=(i,j,k,l,axis)=>cond(prod(herm[orb[i][axis]],herm[orb[k][axis]]),prod(herm[orb[j][axis]],herm[orb[l][axis]]));
let moment=(a,b)=>a%2||b%2?zero:Q(df(a+b-1)*df(a-1)*df(b-1),2n**BigInt((a+b)/2)*fact((a+b)/2));
let pairs=[];for(let i=0;i<L;i++)for(let j=i;j<L;j++)pairs.push([i,j]);let ids=Array.from({length:L},()=>Array(L));pairs.forEach(([i,j],a)=>ids[i][j]=ids[j][i]=a);let I=Array.from({length:pairs.length},()=>Array(pairs.length)),D=1n;
for(let a=0;a<pairs.length;a++)for(let b=a;b<pairs.length;b++){let [i,k]=pairs[a],[j,l]=pairs[b],x=pol(i,j,k,l,'x'),y=pol(i,j,k,l,'y'),z=zero;for(let p=0;p<x.length;p++)for(let q=0;q<y.length;q++)if(x[p][0]&&y[q][0])z=add(z,mul(mul(x[p],y[q]),moment(p,q)));I[a][b]=I[b][a]=z;D=D*z[1]/gcd(D,z[1])}
let integrals=I.map(r=>r.map(q=>(q[0]*(D/q[1])).toString()));
return {orb,ids,D:String(D),integrals};
}
function mat6(ints,cap=3){
const {orb,ids,D}=ints,L=orb.length,base=orb.filter(o=>o.n<=1).length; if(base!==3)throw Error('base');let all=[];for(let a=0;a<L;a++)for(let b=a+1;b<L;b++)for(let c=b+1;c<L;c++)if(orb[c].n<=cap)all.push([a,b,c]);let states=[];
for(let a of all)for(let b of all)if(a.filter(x=>x>=3).length+b.filter(x=>x>=3).length<=2){let q=a.concat(b.map(x=>x+L)),mask=q.reduce((s,i)=>s|(1<<i),0),norm=q.reduce((s,i)=>s*BigInt(orb[i%L].N),1n),one=q.reduce((s,i)=>s+100*(1+orb[i%L].n),0);states.push({q,mask,norm:String(norm),one})}
let integrals=ints.integrals.map(r=>r.map(BigInt)),I=(a,b,c,d)=>integrals[ids[a%L][c%L]][ids[b%L][d%L]],spin=x=>Math.floor(x/L),V=(a,b,c,d)=>(spin(a)===spin(c)&&spin(b)===spin(d)?I(a,b,c,d):0n)-(spin(a)===spin(d)&&spin(b)===spin(c)?I(a,b,d,c):0n);
let pop=x=>{let s=0;while(x){x&=x-1;s++}return s},act=(m,i,create)=>{if(!!(m&(1<<i))===create)throw Error('CAR');return[m^(1<<i),pop(m&((1<<i)-1))%2?-1n:1n]},sig=(m,a,b,c,d,target)=>{let s=1n;for(let [i,cr]of [[c,false],[d,false],[b,true],[a,true]]){let x=act(m,i,cr);m=x[0];s*=x[1]}if(m!==target)throw Error('target');return s};
let entries=[];for(let i=0;i<states.length;i++)for(let j=0;j<=i;j++){let A=states[i],B=states[j],a=A.q.filter(x=>!(B.mask&(1<<x))),b=B.q.filter(x=>!(A.mask&(1<<x))),common=A.q.filter(x=>B.mask&(1<<x));if(a.length>2)continue;let norm=common.reduce((s,k)=>s*BigInt(orb[k%L].N),1n),v=0n;
if(a.length===0){for(let k=0;k<common.length;k++)for(let l=k+1;l<common.length;l++){let x=common[k],y=common[l];v+=V(x,y,x,y)*norm/(BigInt(orb[x%L].N)*BigInt(orb[y%L].N))}}
else if(a.length===1){for(let x of common){let [p,q]=[a[0],x].sort((x,y)=>x-y),[r,s]=[b[0],x].sort((x,y)=>x-y);v+=sig(B.mask,p,q,r,s,A.mask)*V(p,q,r,s)*norm/BigInt(orb[x%L].N)}}
else v=sig(B.mask,a[0],a[1],b[0],b[1],A.mask)*V(a[0],a[1],b[0],b[1])*norm;
if(v!==0n||i===j)entries.push([i,j,String(v)]);
}
return {states,entries,D};
}

function fit6(m,dimCap=3){let n=m.states.length,idx=m.states.map((s,i)=>s.q.every(x=>(x%10)<(dimCap===2?6:10))?i:-1).filter(i=>i>=0),set=new Set(idx),norm=m.states.map(s=>Number(s.norm)),one=m.states.map(s=>s.one),entries=m.entries.filter(([i,j])=>set.has(i)&&set.has(j)).map(([i,j,v])=>[i,j,Number(v)*10*Math.sqrt(Math.PI/2)/Number(m.D)/Math.sqrt(norm[i]*norm[j])]);let diag=Float64Array.from(one),rows=Float64Array.from(one);for(let [i,j,v]of entries){if(i===j)diag[i]+=v;rows[i]+=Math.abs(v);if(i!==j)rows[j]+=Math.abs(v)}let shift=Math.ceil(Math.max(...idx.map(i=>rows[i])))+1;
let vec=new Float64Array(n);vec[0]=1;let apply=v=>{let w=Float64Array.from(v,(x,i)=>x*one[i]);for(let [i,j,a]of entries){w[i]+=a*v[j];if(i!==j)w[j]+=a*v[i]}return w},dot=(a,b)=>idx.reduce((s,i)=>s+a[i]*b[i],0);
for(let k=0;k<1200;k++){let w=apply(vec);for(let i of idx)w[i]=shift*vec[i]-w[i];let z=Math.sqrt(dot(w,w));for(let i of idx)vec[i]=w[i]/z}
let E=dot(vec,apply(vec)),q=Array.from(vec,(x,i)=>Math.round(1e12*x/Math.sqrt(norm[i])));return{dimCap,n:idx.length,shift,E,q,res:Math.sqrt(idx.reduce((s,i)=>s+(apply(vec)[i]-E*vec[i])**2,0))}}

function exact6(m,fits){const abs=a=>a<0n?-a:a,R=10n**100n,T=10n**12n,F=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),C=(a,b)=>-F(-a,b),root=(n,k)=>{let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/k)+1),p=BigInt(k);while(b-a>1n){let m=(a+b)/2n;if(m**p<=n)a=m;else b=m}if(!(a**p<=n&&b**p>n))throw Error('root');return a},at=(d,N)=>{let lo=0n,hi=0n;for(let j=0;j<N;j++){let den=BigInt(2*j+1)*d**BigInt(2*j+1),n=(j%2?-R:R);lo+=F(n,den);hi+=C(n,den)}let rem=C(R,BigInt(2*N+1)*d**BigInt(2*N+1));return N%2?[lo-rem,hi]:[lo,hi+rem]},p=at(5n,100),q=at(239n,45),pi=[16n*p[0]-4n*q[1],16n*p[1]-4n*q[0]],klo=10n*root(F(pi[0]*R,2n),2),khi=10n*(root(C(pi[1]*R,2n),2)+1n);
let seed=Array(m.states.length).fill(0);seed[0]=1;let result=[];
for(let f of [{dimCap:1,n:1,q:seed},...fits]){let a=f.q.map(BigInt),N=0n,H0=0n,V=0n;for(let i=0;i<a.length;i++){let w=a[i]**2n*BigInt(m.states[i].norm);N+=w;H0+=w*BigInt(m.states[i].one)}for(let [i,j,v] of m.entries)V+=(i===j?1n:2n)*a[i]*a[j]*BigInt(v);if(N<=0n||V<=0n)throw Error('positive');let D=BigInt(m.D),lo=F((H0*D*R+V*klo)*T,N*D*R),hi=C((H0*D*R+V*khi)*T,N*D*R);result.push({cap:f.dimCap,n:f.n,N:String(N),H0:String(H0),V:String(V),lo:String(lo),hi:String(hi)})}
let wk=1100n*root(15n*R*R/16n,2),vc=3n*root(703125n*R**3n/2n,3)/2n,L=F((wk+vc)*T,R);
let gap=L-BigInt(result[2].hi),gain=[BigInt(result[0].lo)-BigInt(result[2].hi),BigInt(result[0].hi)-BigInt(result[2].lo)],match=[BigInt(result[1].lo)-BigInt(result[2].hi),BigInt(result[1].hi)-BigInt(result[2].lo)];
return{scale:String(T),rootScale:String(R),pi:pi.map(String),k:[String(klo),String(khi)],result,L:String(L),gap:String(gap),gain:gain.map(String),match:match.map(String),nominalGap:String(BigInt(result[2].hi)-111979n*T/100n),accuracyMiss:String(BigInt(result[2].hi)-111989n*T/100n)};
}


function extension6(baseMat,baseFit) {
 const ints=ints6(4),{orb,ids,D}=ints,L=orb.length;
 const integrals=ints.integrals.map(r=>r.map(BigInt)),spin=x=>Math.floor(x/L),I=(a,b,c,d)=>integrals[ids[a%L][c%L]][ids[b%L][d%L]],
 V=(a,b,c,d)=>(spin(a)===spin(c)&&spin(b)===spin(d)?I(a,b,c,d):0n)-(spin(a)===spin(d)&&spin(b)===spin(c)?I(a,b,d,c):0n);
 let pop=x=>{let s=0;while(x){x&=x-1;s++}return s},act=(m,i,create)=>{if(!!(m&(1<<i))===create)throw Error('CAR');return[m^(1<<i),pop(m&((1<<i)-1))%2?-1n:1n]},sig=(m,a,b,c,d,target)=>{let s=1n;for(let [i,cr]of [[c,false],[d,false],[b,true],[a,true]]){let z=act(m,i,cr);m=z[0];s*=z[1]}if(m!==target)throw Error('target');return s};
 const NN=orb.map(x=>BigInt(x.N));
 function state(q) {return {q,mask:q.reduce((m,i)=>m|(1<<i),0),norm:q.reduce((s,i)=>s*NN[i%L],1n).toString(),one:q.reduce((s,i)=>s+100*(1+orb[i%L].n),0)}}
 function cell(A,B) {let diff=A.mask^B.mask;if(pop(diff)>4)return 0n;let a=A.q.filter(x=>!(B.mask&(1<<x))),b=B.q.filter(x=>!(A.mask&(1<<x))),c=A.q.filter(x=>B.mask&(1<<x)),norm=c.reduce((s,k)=>s*NN[k%L],1n),v=0n;
  if(a.length===0){for(let k=0;k<c.length;k++)for(let l=k+1;l<c.length;l++){let x=c[k],y=c[l];v+=V(x,y,x,y)*(norm/(NN[x%L]*NN[y%L]))}}
  else if(a.length===1){for(let x of c){let [p,q]=[a[0],x].sort((x,y)=>x-y),[r,s]=[b[0],x].sort((x,y)=>x-y);v+=sig(B.mask,p,q,r,s,A.mask)*V(p,q,r,s)*(norm/NN[x%L])}}
  else v=sig(B.mask,a[0],a[1],b[0],b[1],A.mask)*V(a[0],a[1],b[0],b[1])*norm;return v;
 }
 const old=baseMat.states.map(s=>state(s.q.map(x=>x<10?x:x+L-10)));
 if(old.length!==610||L!==15||old.some((s,i)=>s.norm!==baseMat.states[i].norm||s.one!==baseMat.states[i].one))throw Error('embed');
 const qold=baseFit.q.map(BigInt), nz=qold.map((v,i)=>v!==0n?i:-1).filter(i=>i>=0), Nold=qold.reduce((s,v,i)=>s+v*v*BigInt(old[i].norm),0n),HF=old[0];
 const candidates=[],counts={shell4:0,triple3:0}, all=[];
 for(let a=0;a<L;a++)for(let b=a+1;b<L;b++)for(let c=b+1;c<L;c++) all.push([a,b,c]);
 let scanned=0;
 for(let a of all)for(let b of all){const promotions=a.filter(x=>x>=3).length+b.filter(x=>x>=3).length,ac=a[2],bc=b[2];let tag=promotions<=2&&(ac>=10||bc>=10)?'shell4':promotions===3&&ac<10&&bc<10?'triple3':null;if(!tag)continue;
  const st=state(a.concat(b.map(x=>x+L)));counts[tag]++;
  let residual=0n;for(let i of nz){let w=cell(st,old[i]);residual+=qold[i]*w;scanned++;}
  let hf=cell(st,HF);
  const K=10*Math.sqrt(Math.PI/2)/Number(D),norm=Number(st.norm),den=st.one-1119.978664725566;
  if(!(den>0))throw Error('den');
  const r=Number(residual)*K/Math.sqrt(Number(Nold)*norm), f=Number(hf)*K/Math.sqrt(Number(HF.norm)*norm);
  candidates.push({...st,tag,residual:String(residual),hf:String(hf),scoreA:r*r/den,scoreB:f*f/den});
 }
 if(new Set(candidates.map(x=>x.mask)).size!==candidates.length)throw Error('duplicate');
 const take=key=>candidates.slice().sort((a,b)=>b[key]-a[key]||a.mask-b.mask).slice(0,128);
 const sels=[take('scoreA'),take('scoreB')], oldEntries=[];
 for(let i=0;i<old.length;i++)for(let j=0;j<=i;j++){let v=cell(old[i],old[j]);if(v!==0n||i===j)oldEntries.push([i,j,String(v)]);}
 // Independently ensure same exact old matrix by common denominator.
 if(oldEntries.length!==baseMat.entries.length)throw Error('old cell count');
 for(let k=0;k<oldEntries.length;k++){let [i,j,v]=oldEntries[k],b=baseMat.entries[k];if(i!==b[0]||j!==b[1]||BigInt(v)*BigInt(baseMat.D)!==BigInt(b[2])*BigInt(D))throw Error('old matrix exact');}
 function calc(sel) {
  const states=old.concat(sel.map(({q,mask,norm,one})=>({q,mask,norm,one}))), n=states.length,entries=oldEntries.slice();
  for(let i=old.length;i<n;i++)for(let j=0;j<=i;j++){let v=cell(states[i],states[j]);if(v!==0n||i===j)entries.push([i,j,String(v)]);}
  const norm=states.map(s=>Number(s.norm)),one=states.map(s=>s.one),ee=entries.map(([i,j,v])=>[i,j,Number(v)*10*Math.sqrt(Math.PI/2)/Number(D)/Math.sqrt(norm[i]*norm[j])]);
  let rows=Float64Array.from(one);for(let [i,j,v]of ee){rows[i]+=Math.abs(v);if(i!==j)rows[j]+=Math.abs(v);}
  const shift=Math.ceil(Math.max(...rows))+1;
  let vec=Float64Array.from(states,(_,i)=>i<610?Number(qold[i])*Math.sqrt(norm[i])/Math.sqrt(Number(Nold)):0);
  const apply=v=>{let w=Float64Array.from(v,(x,i)=>x*one[i]);for(let [i,j,a]of ee){w[i]+=a*v[j];if(i!==j)w[j]+=a*v[i]}return w};
  const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
  for(let k=0;k<1200;k++){let w=apply(vec);for(let i=0;i<n;i++)w[i]=shift*vec[i]-w[i];let z=Math.sqrt(dot(w,w));for(let i=0;i<n;i++)vec[i]=w[i]/z;}
  const w=apply(vec),E=dot(vec,w),q=Array.from(vec,(x,i)=>Math.round(1e12*x/Math.sqrt(norm[i]))),res=Math.sqrt(vec.reduce((s,x,i)=>s+(w[i]-E*x)**2,0));
  if(!q.every(Number.isSafeInteger))throw Error('rounded unsafe');
  const m={states,entries,D};
  // exact6 computes ancillary comparisons using its old 3-row convention; consume only its result rows.
  const fit={dimCap:4,n,q}, prior={dimCap:3,n:610,q:baseFit.q.concat(Array(128).fill(0))},check=exact6(m,[prior,fit]);
  return {states,entries,fit:{E,q,res,shift},checked:check.result,scale:check.scale,k:check.k,pi:check.pi};
 }
 const arms=sels.map(calc);return{D,orb,counts,scanned,nz:nz.length,Nold:String(Nold),candidates,selection:sels.map(s=>s.map(c=>c.mask)),arms};
}

function run(baseMat,baseFit){
 let r=extension6(baseMat,baseFit);
 return {D:r.D,orb:r.orb,counts:r.counts,scanned:r.scanned,nz:r.nz,Nold:r.Nold,candidates:r.candidates.map(c=>[c.mask,c.tag,c.norm,c.one,c.residual,c.hf,c.scoreA,c.scoreB]),selection:r.selection,arms:r.arms.map(a=>({rowCount:a.entries.length,fit:a.fit,checked:a.checked,scale:a.scale,k:a.k,pi:a.pi}))};
}
if(typeof require!=="undefined"&&require.main===module){let fs=require('fs');let b=JSON.parse(fs.readFileSync(process.argv[2],"utf8")),f=JSON.parse(fs.readFileSync(process.argv[3],"utf8"))[1];console.log(JSON.stringify(run(b,f)));}
