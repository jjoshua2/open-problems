function check(mom,rows,old,norm){
const N=BigInt(norm), A=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+(b[i]??0n)),scale=(a,k)=>a.map(x=>k*x),mul=(a,b)=>a.reduce((s,x,i)=>A(s,Array(i).fill(0n).concat(scale(b,x))),[]),evalP=(p,x)=>p.reduce((s,c,i)=>s+c*x**BigInt(i),0n),der=p=>p.slice(1).map((c,i)=>c*BigInt(i+1)),sub=(a,b)=>A(a,scale(b,-1n)),shift=(p,k)=>p.reduce((s,c,i)=>{let q=[1n];for(let j=0;j<i;j++)q=mul(q,[k,1n]);return A(s,scale(q,c))},[]),P=a=>a.length===1?a.map(BigInt):[BigInt(a[2]),-BigInt(a[1]),BigInt(a[0])],assert=(x,m)=>{if(!x)throw Error(m)},cmp=(a,b)=>a[0]*b[1]-a[1]*b[0],eq=(a,b)=>{assert(a.length===b.length&&a.every((x,i)=>x===BigInt(b[i])),'coeff')},ceil=(a,b)=>a>=0n?(a+b-1n)/b:a/b,results=[];
let oldCount=0;
for(let r of mom){let D=P(r.mom.D),I=P(r.mom.inner),s=BigInt(r.mom.single),D2=mul(D,D),B=scale(D2,N*N),Q=A(scale(mul(I,D),N*N),scale(D2,s*N)),W=scale(D,N*N),H=A(scale(I,N*N),scale(D,s*N));assert(D[2]===N*N&&(r.nseam?4n*D[2]*D[0]>D[1]**2n:D[0]===0n&&D[1]===0n),'positive norm');
for(let [aa,bb] of r.mom.outer){let a=P(aa),b=P(bb),ap=aa.length===3,bp=bb.length===3;
if(ap&&bp){Q=A(Q,scale(mul(a,b),N*N));assert(a[2]*b[2]%(N*N)===0n,'exact infinity');H=A(H,sub(A(scale(a,b[2]),scale(b,a[2])),scale(D,a[2]*b[2]/(N*N))))}
else if(ap||bp){let u=ap?a:b,v=ap?b:a;Q=A(Q,scale(mul(u,D),N*v[0]));H=A(H,scale(u,N*v[0]))}
else {Q=A(Q,scale(D2,a[0]*b[0]));H=A(H,scale(D,a[0]*b[0]))}}
let E=d=>[evalP(Q,d),evalP(B,d)],F=d=>[evalP(H,d),evalP(W,d)],inf=[Q[4],B[4]];
assert(cmp(inf,[H[2],W[2]])===0n,'infinity');for(let o of old.filter(o=>o.L===r.L&&o.axis===r.axis&&o.nseam===r.nseam)){assert(cmp(E(BigInt(o.den)),o.E.map(BigInt))===0n,'old');oldCount++}
if(!r.nseam)continue;let row=rows.find(x=>x.L===r.L&&x.axis===r.axis&&x.n===r.nseam);for(let [a,k] of [[Q,'Q'],[B,'B'],[H,'H'],[W,'W']])eq(a,row.poly[k]);
for(let [a,b,k] of [[Q,B,'exact'],[H,W,'pred']]){let delta=sub(mul(shift(a,1n),b),mul(a,shift(b,1n))),tail=shift(delta,7n);assert(tail.every(x=>x>=0n),'tail');for(let j=1n;j<7n;j++)assert(cmp([evalP(a,j),evalP(b,j)],[evalP(a,7n),evalP(b,7n)])>0n,'finite strict');assert(cmp([evalP(a,7n),evalP(b,7n)],[a[a.length-1],b[b.length-1]])<0n,'infinity strict');assert(row[k].best===7,'best');}
let dp=sub(mul(der(H),W),mul(H,der(W))),lo=BigInt(r.nseam===1?7:6),hi=lo+1n;
assert(evalP(dp,lo)<0n&&evalP(dp,hi)>0n&&dp[2]>0n,'root minimum');
let e=E(7n),site=[e[0],e[1]*BigInt(20*r.L*r.L)];assert(cmp(e,row.exactRaw.map(BigInt))===0n&&cmp(site,row.exactSite.map(BigInt))===0n,'exact fraction');assert(String(ceil(site[0]*10n**12n,site[1]))===row.outwardSite&&String(ceil(e[0]*10n**12n,e[1]))===row.outwardRaw,'outward');
results.push({L:r.L,axis:r.axis,n:r.nseam,site:row.outwardSite,raw:row.outwardRaw,derivative:[String(evalP(dp,lo)),String(evalP(dp,hi))],Ddiscriminant:String(4n*D[2]*D[0]-D[1]**2n),strictGainOver8:cmp(E(7n),E(8n))<0n});}
assert(oldCount===54,'old census');for(let r of rows.filter(x=>x.n===2)){let a=rows.find(x=>x.n===1&&x.axis===r.axis&&x.L===r.L);assert(cmp(r.exactRaw.map(BigInt),a.exactRaw.map(BigInt))<0n,'two beats one')}
return {oldCount,results};}