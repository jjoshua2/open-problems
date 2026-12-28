function independentGram(q0){
 const masks=k=>Array.from({length:1024},(_,i)=>i).filter(x=>x.toString(2).replace(/0/g,"").length===k),m5=masks(5),m4=masks(4),idx4=new Map(m4.map((x,i)=>[x,i])),rot=x=>x>>9|((x&511)<<1),rotate=x=>rot(x&1023)|rot(x>>10)<<10,canonical=x=>{let z=x,y=rotate(x);while(y!==x){if(y<z)z=y;y=rotate(y)}return z},q=q0.map(BigInt),reps=new Map;for(let d of m5)for(let u of m5){let x=u|d<<10;if(canonical(x)===x)reps.set(x,q[reps.size])}if(reps.size!==q.length)throw Error("reps");
 let Z=0n,cols=Array.from({length:44100},()=>[]),amp=0;for(let d of m5)for(let u of m5){let x=u|d<<10,v=reps.get(canonical(x)),occ=Array.from({length:20},(_,i)=>i).filter(i=>x>>i&1);Z+=v*v;for(let i=0;i<5;i++)for(let j=5;j<10;j++){let up=occ[i],dn=occ[j]-10,s=(i+j-1)%2?-1n:1n,id=idx4.get(u^(1<<up))+210*idx4.get(d^(1<<dn));cols[id].push([up*10+dn,s*v]);amp++}}
 let G=Array.from({length:100},()=>Array(100).fill(0n)),products=0;for(let col of cols){if(col.length!==36)throw Error("complete");col.sort((a,b)=>a[0]-b[0]);for(let i=0;i<36;i++)for(let j=0;j<=i;j++){let [a,x]=col[i],[b,y]=col[j];G[a][b]+=x*y;products++}}
 for(let i=0;i<100;i++)for(let j=0;j<i;j++)G[j][i]=G[i][j];return {N:String(Z),G:G.map(x=>x.map(String)),amp,products,orbits:reps.size,columns:cols.length}
}
function countsIndependent(raw){
const N=BigInt(raw.N),G=raw.G.map(r=>r.map(BigInt)),T=1000000n;
let bases={full:Array.from({length:100},(_,i)=>[[i,1n]]),singlet:[],triplet:[],onsite:Array.from({length:10},(_,i)=>[[11*i,1n]]),K0:[],Kpi:[]};
for(let i=9;i>=0;i--)for(let j=i;j>=0;j--){let k=10*i+j,l=10*j+i;bases.singlet.push(i===j?[[k,1n]]:[[k,1n],[l,1n]]);if(i!==j)bases.triplet.push([[k,1n],[l,-1n]])}
for(let d=9;d>=0;d--){bases.K0.push(Array.from({length:10},(_,i)=>[i*10+(i+d)%10,1n]));bases.Kpi.push(Array.from({length:10},(_,i)=>[i*10+(i+d)%10,i%2?-1n:1n]))}
bases.full.reverse();bases.onsite.reverse();
let grid={full:[905897,905898,932206,932207],singlet:[905897,905898,932206,932207],triplet:[827068,827069],onsite:[172533,172534,187617,187618],K0:[932206,932207],Kpi:[932206,932207]},out={};
for(let [label,B]of Object.entries(bases)){let H=B.map(a=>B.map(b=>a.reduce((s,[i,x])=>s+b.reduce((t,[j,y])=>t+x*y*G[i][j],0n),0n))),n=B.length;out[label]=[];for(let t of grid[label]){let M=H.map((r,i)=>r.map((x,j)=>(i===j?BigInt(t)*N*BigInt(B[i].length):0n)-T*x)),prev=1n,neg=0,signs=[];for(let k=0;k<n;k++){let d=M[k][k];if(!d)throw Error("zero");let s=d*prev<0n?-1:1;signs.push(s);if(s<0)neg++;for(let i=k+1;i<n;i++)for(let j=k+1;j<=i;j++){let a=M[i][j]*d-M[i][k]*M[j][k];if(a%prev)throw Error("div");M[i][j]=a/prev}prev=d}out[label].push({t,n,negative:neg,signs})}}
return out
}
function etaIndependent(q0){
 let m=Array.from({length:1024},(_,i)=>i).filter(x=>x.toString(2).replace(/0/g,"").length===5),rot=x=>x>>9|((x&511)<<1),rotate=x=>rot(x&1023)|rot(x>>10)<<10,canon=x=>{let y=rotate(x),z=x;while(y!==x){z=Math.min(z,y);y=rotate(y)}return z},reps=new Map,Q=new Map;for(let d of m)for(let u of m){let x=u|d<<10,k=canon(x);if(x===k)reps.set(k,BigInt(q0[reps.size]));Q.set(x,reps.get(k))}
 let C=x=>{let s=0;for(let i=0;i<10;i++)s+=(i%2?-1:1)*(((x>>i)&1)+((x>>(i+10))&1)-1);return BigInt(s)},norm=x=>Array.from(x.values()).reduce((a,b)=>a+b*b,0n),res=[];
 function scatter(plus){let p=new Map,e=new Map,comm=new Map;function add(m,k,v){m.set(k,(m.get(k)||0n)+v)}
 for(let [x,v]of Q){let occ=Array.from({length:20},(_,i)=>i).filter(i=>x>>i&1);for(let i=0;i<10;i++){let a=occ.indexOf(i),b=occ.indexOf(10+i),s,child;if(plus){if(a>=0||b>=0)continue;let k=occ.filter(j=>j<10+i).length,l=occ.filter(j=>j<i).length;s=(k+l)%2?-1n:1n;child=x|(1<<i)|(1<<(10+i))}else{if(a<0||b<0)continue;s=(a+b-1)%2?-1n:1n;child=x^(1<<i)^(1<<(10+i))}let amp=v*s,eta=amp*(i%2?-1n:1n);add(p,child,amp);add(e,child,eta);add(comm,child,eta*(C(x)-C(child)))}}
 for(let[k,v]of p)if(comm.get(k)!==(plus?-2n:2n)*v)throw Error("eta");return {plus,pairNorm:String(norm(p)),etaNorm:String(norm(e)),images:p.size,checks:comm.size}}
 return {rows:[scatter(true),scatter(false)],chargeNorm:String(Array.from(Q).reduce((s,[k,v])=>s+C(k)**2n*v*v,0n)),norm:String(norm(Q))}
}
function orbitalIndependent(raw,alpha,prior){
 const S=10n**15n,N=BigInt(raw.N),G=raw.G.map(a=>a.map(BigInt)),ceil=(a,b)=>(a+b-1n)/b,floor=(a,b)=>a/b,root=(a,b)=>{let l=0n,u=1n;while(u*u*b<a)u*=2n;while(u-l>1n){let m=(u+l)>>1n;if(m*m*b>=a)u=m;else l=m}return a===0n?0n:u};
 let trace=922337n,err=25n*trace,band=(a,b)=>[BigInt(a)*10n**9n-err,BigInt(b)*10n**9n+err],top=band(932206,932207),second=band(905897,905898),trip=band(827068,827069),on=band(187617,187618),onSecond=band(172533,172534),v=Array.from({length:100},(_,i)=>BigInt(alpha[(i%10+10-Math.floor(i/10))%10])),norm=v.reduce((s,a)=>s+a*a,0n),y=G.map(r=>r.reduce((s,a,i)=>s+a*v[i],0n)),h=v.reduce((s,a,i)=>s+a*y[i],0n),k=y.reduce((s,a)=>s+a*a,0n),varNum=norm*k-h*h,mu=[floor(h*S,N*norm),ceil(h*S,N*norm)],res=root(varNum*S*S,N*N*norm*norm),d=ceil((res+err)*S,mu[0]-second[1]),weights=alpha.map(x=>BigInt(x)**2n),W=weights.reduce((s,x)=>s+x,0n),weight=x=>[floor(x*S,W)-d,ceil(x*S,W)+d],Wd=[BigInt(prior.charge.Wl),BigInt(prior.charge.Wu)];
 return JSON.parse(JSON.stringify({err,top,second,trip,on,onSecond,topGap:top[0]-second[1],singletTripletGap:top[0]-trip[1],onsiteGap:on[0]-onSecond[1],mu,res,d,norm,h,k,varNum,onWeight:weight(weights[0]),nnWeight:weight(weights[1]+weights[9]),disp:weights.map(weight),uniformPair:[floor(Wd[0],20n),ceil(Wd[1],20n)],addWeight:[floor(Wd[0],2n),ceil(Wd[1],2n)],pairChi:[prior.charge.L,prior.charge.U]},(k,v)=>typeof v==="bigint"?String(v):v))
}