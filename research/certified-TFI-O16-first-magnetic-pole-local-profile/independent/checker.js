function peer(qs,evenDelete,oddDelete,authorRows,prior,resFirst){
const S=65536,SF=10n**30n,A=10n**18n,T=10n**12n;
const insist=(x,m)=>{if(!x)throw Error(m)};
const bits=Array.from({length:16},(_,i)=>1<<i);
const weight=new Uint8Array(S);for(let x=1;x<S;x++)weight[x]=weight[x&(x-1)]+1;
const rotate=x=>{let y=0;for(let k=0;k<16;k++)if(x&bits[k])y|=bits[4*(k%4)+3-(k>>2)];return y};
const mirror=x=>{let y=0;for(let k=0;k<16;k++)if(x&bits[k])y|=bits[4*(k>>2)+3-(k%4)];return y};
const transpose=x=>{let y=0;for(let k=0;k<16;k++)if(x&bits[k])y|=bits[4*(k%4)+(k>>2)];return y};
const id=new Int32Array(S);id.fill(-1);let reps=[],sizes=[],orbitParity=[0,0],sizeHist={};
for(let x=0;x<S;x++)if(id[x]<0){let z=x,orb=new Set;for(let a=0;a<4;a++){orb.add(z);orb.add(mirror(z));z=rotate(z)};let o=reps.length;reps.push(x);sizes.push(orb.size);orbitParity[weight[x]&1]++;sizeHist[orb.size]=(sizeHist[orb.size]||0)+1;for(const y of orb){insist(id[y]===-1&&y>=x,"bad independent orbit");id[y]=o;}}
insist(reps.length===8548&&orbitParity[0]===4324&&orbitParity[1]===4224,"orbit census");
const edge=[];for(let i=0;i<16;i++)for(let j=i+1;j<16;j++)if(Math.abs((i>>2)-(j>>2))+Math.abs(i%4-j%4)===1)edge.push(bits[i]|bits[j]);
insist(edge.length===24,"bond list");
const connectivity=[];for(let p=0;p<2;p++){let seen=new Uint8Array(S);let queue=[p];seen[p]=1;for(let head=0;head<queue.length;head++)for(const b of edge){let y=queue[head]^b;if(!seen[y]){seen[y]=1;queue.push(y)}}insist(queue.length===32768&&queue.every(x=>(weight[x]&1)===p),"parity graph");connectivity.push(queue.length);}
const divfloor=(a,b)=>{insist(b>0n,"den");return a>=0n?a/b:-((-a+b-1n)/b)};
const divceil=(a,b)=>-divfloor(-a,b);
function sqrtfloor(a){insist(a>=0n,"sqrt");let lo=0n,hi=1n;while(hi*hi<=a)hi*=2n;while(hi-lo>1n){let m=(lo+hi)/2n;if(m*m<=a)lo=m;else hi=m;}return lo;}
function sqrtRatio(a,b){let l=sqrtfloor(a/b);return [l,l*l*b===a?l:l+1n]}
const full=q=>Array.from(id,i=>{let v=q.q[i];insist(Number.isSafeInteger(v)&&v>=0,"bad integer q");return BigInt(v)});
function action(q,p,h,del=-1){let n=0n,f=0n,k=0n,links=0,rows=0;let v=new Array(S).fill(0n);let lower=null;
for(let x=0;x<S;x++){let allowed=(weight[x]&1)===p&&x!==del;insist(allowed?q[x]>0n:q[x]===0n,"support");if(!allowed)continue;rows++;n+=q[x]*q[x];v[x]=BigInt(2*h*(2*weight[x]-16))*q[x];}
for(const b of edge)for(let x=0;x<S;x++)if(q[x]!==0n){let y=x^b;if(y>x&&q[y]!==0n){v[x]-=2n*q[y];v[y]-=2n*q[x];links++;}}
for(let x=0;x<S;x++)if(q[x]!==0n){f+=q[x]*v[x];k+=v[x]*v[x];let den=2n*q[x];if(lower===null||v[x]*lower[1]<lower[0]*den)lower=[v[x],den]}
return {N:n,H:f,K:k,delta:n*k-f*f,lower,lowerTick:divfloor(T*lower[0],lower[1]),upperTick:divceil(T*f,2n*n),rows,links}}
const eq=(a,b,msg)=>insist(BigInt(a)===BigInt(b),msg);
const conv=(o)=>JSON.parse(JSON.stringify(o,(_,v)=>typeof v==="bigint"?String(v):v));
function format(x){let sg=x<0n?"-":"";let s=String(x<0n?-x:x).padStart(31,"0");return sg+s.slice(0,-30)+"."+s.slice(-30)}
const tick18=s=>{let [x,y]=s.split(".");return BigInt(x)*A+BigInt(y)};
const scale=SF/A;
const checkNested=(bound,a)=>{insist(divfloor(bound[0],scale)>=tick18(a[0])&&divceil(bound[1],scale)<=tick18(a[1]),"author interval not enclosing");}
const classes=[];const siteClass=new Int8Array(16);siteClass.fill(-1);
for(let i=0;i<16;i++)if(siteClass[i]<0){let x=bits[i],z=x,orb=new Set;for(let a=0;a<4;a++){orb.add(z);orb.add(mirror(z));z=rotate(z)}let sites=[...orb].map(x=>bits.indexOf(x)).sort((a,b)=>a-b);let c=classes.length;classes.push(sites);for(const j of sites)siteClass[j]=c;}
insist(JSON.stringify(classes)===JSON.stringify([[0,3,12,15],[1,2,4,7,8,11,13,14],[5,6,9,10]]),"site orbits");
const results=[];
for(let j=0;j<2;j++){let h=1+2*j,es=full(qs[2*j]),os=full(qs[2*j+1]);const even=action(es,0,h),odd=action(os,1,h),ed=action(full(evenDelete[j]),0,h,0);let od0=oddDelete[j];let map=new Map(od0.rep.map((x,i)=>[x,BigInt(od0.qi[i])]));let oddVec=Array.from({length:S},(_,x)=>(weight[x]&1)&&x!==32?map.get(Math.min(x,transpose(x))):0n);let od=action(oddVec,1,h,32);
for(const [a,b] of [[even,resFirst.rows[3*j]],[odd,resFirst.rows[3*j+1]],[ed,resFirst.rows[3*j+2]]]){for(const k of ["N","H","rows"])eq(a[k],b[k],k+" prior first row");eq(a.lowerTick,b.L,"same parity lower");eq(a.upperTick,b.U,"same parity upper");eq(a.links,b.edges,"links")}
const odRef=prior.odd[j];eq(od.N,odRef.N,"odd compression N");eq(od.H,odRef.H,"odd compression H");eq(od.links*2,odRef.links,"odd compression links");insist(od.lower[0]*BigInt(odRef.Lden)===BigInt(odRef.Lnum)*od.lower[1],"odd compression lower");eq(od.rows,odRef.rows,"odd compression rows");
insist(even.upperTick<odd.lowerTick&&odd.upperTick<ed.lowerTick&&odd.upperTick<od.lowerTick,"global first");
const err=[];
for(const [i,r,B] of [[0,even,ed.lowerTick],[1,odd,od.lowerTick]]){let ref=prior.magnetic.res[2*j+i],ar=authorRows.results[j].res[i];for(let k of ["N","H","K","delta"]){eq(r[k],ref[k],"prior moment "+k);eq(r[k],ar[{N:"n",H:"h",K:"k",delta:"d"}[k]],"author moment "+k)}eq(B,ref.L,"B");let dist=2n*r.N*B-r.H*T;insist(dist>0n&&r.delta>=0n,"residual pole");eq(dist,ref.dist,"dist");let bound=sqrtRatio(2n*r.delta*T*T*SF*SF,dist*dist)[1];insist(divceil(bound,scale)<=BigInt(ar.err),"author delta");err.push(bound);}
const C=Array(16).fill(0n),D=Array(16).fill(0n),mE=new Array(S).fill(0n),mO=new Array(S).fill(0n);let Lcount=0,Rcount=0;
for(let i=0;i<16;i++)for(let x=0;x<S;x++)if(es[x]>0n){let y=x^bits[i];C[i]+=es[x]*os[y];mE[y]+=es[x];Lcount++;}
for(let i=0;i<16;i++)for(let x=0;x<S;x++)if(os[x]>0n){let y=x^bits[i];D[i]+=os[x]*es[y];mO[y]+=os[x];Rcount++;}
insist(Lcount===524288&&Rcount===Lcount,"operator links");
for(let i=0;i<16;i++){eq(C[i],D[i],"reverse");eq(C[i],authorRows.results[j].C[i],"author local contraction");eq(C[i],C[classes[siteClass[i]][0]],"site class")}
let cross=C.reduce((a,b)=>a+b),m2e=mE.reduce((a,b)=>a+b*b,0n),m2o=mO.reduce((a,b)=>a+b*b,0n),pref=prior.magnetic.final.out[j];eq(cross,pref.cross,"uniform cross");eq(m2e,pref.m2,"uniform m2");eq(m2o,pref.m2odd,"uniform odd m2");
const den=even.N*odd.N,E=err[0]+err[1];let it=C.map(c=>{let [lo,hi]=sqrtRatio(c*c*SF*SF,den);return [lo-E,hi+E]});insist(it.every(([lo,hi])=>lo>0n&&hi<SF),"positive amps");
let shares=it.map(([lo,hi])=>[divfloor(lo*lo,SF),divceil(hi*hi,SF)]);
const group=(c,side)=>classes[c].reduce((x,i)=>x+shares[i][side],0n);
let ratios=classes.map((c,idx)=>{let lo=group(idx,0),hi=group(idx,1),otherLo=shares.reduce((s,x,i)=>s+(siteClass[i]===idx?0n:x[0]),0n),otherHi=shares.reduce((s,x,i)=>s+(siteClass[i]===idx?0n:x[1]),0n);return [divfloor(SF*lo,lo+otherHi),divceil(SF*hi,hi+otherLo)]});
let rel=[divfloor(it[5][0]*SF,it[0][1]),divceil(it[5][1]*SF,it[0][0])];
let [ulo,uhi]=sqrtRatio(cross*cross*SF*SF,256n*den),unif=[ulo-E,uhi+E];
let total=[shares.reduce((s,x)=>s+x[0],0n),shares.reduce((s,x)=>s+x[1],0n)];
for(let c=0;c<3;c++){let r=authorRows.results[j].local[c],i=classes[c][0];checkNested(it[i],r.amplitude);checkNested(shares[i],r.localPoleFraction);checkNested(ratios[c],r.intensityShare)}checkNested(rel,authorRows.results[j].ratio);checkNested(unif,authorRows.results[j].uniform);checkNested(total,authorRows.results[j].totalLocalIntensity);
results.push({h,even:conv(even),odd:conv(odd),evenDelete:conv(ed),oddDelete:conv(od),err:err.map(format),C:conv(C),D:conv(D),cross:String(cross),m2e:String(m2e),m2o:String(m2o),links:Lcount,amplitude:classes.map(c=>it[c[0]].map(format)),localFraction:classes.map(c=>shares[c[0]].map(format)),share:ratios.map(x=>x.map(format)),relative:rel.map(format),relativeTicks:conv(rel),shareTicks:conv(ratios),uniform:unif.map(format),total:total.map(format)});
}
const [l,r]=results.map(x=>x.relativeTicks.map(BigInt));const g={ratioGe15:2n*r[0]>=3n*SF,ratioDiffGe02:r[0]-l[1]>=SF/5n,centerShareGtThird:3n*BigInt(results[1].shareTicks[2][0])>SF,cornerShareLtFifth:5n*BigInt(results[1].shareTicks[0][1])<SF};insist(Object.values(g).every(Boolean),"locked gate");
return {precision:"30 decimal outward",orbits:reps.length,orbitParity,sizeHist,connectivity,bonds:edge.length,classes,results,g};
}