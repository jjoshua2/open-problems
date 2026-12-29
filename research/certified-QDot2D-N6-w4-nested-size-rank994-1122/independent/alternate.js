function independently(base,fit,priorReceipt,nextReceipt,receipt){
const ck=(x,msg)=>{if(!x)throw Error(msg)},fact=n=>{let a=1n;for(let i=2;i<=n;i++)a*=BigInt(i);return a},df=n=>{let a=1n;for(let i=n;i>0;i-=2)a*=BigInt(i);return a},gcd=(a,b)=>{a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a},rat=(a,b=1n)=>{let g=gcd(a,b);return[a/g,b/g]},add=([a,b],[c,d])=>rat(a*d+c*b,b*d),mult=([a,b],[c,d])=>rat(a*c,b*d);
let orb=[];for(let n=0;n<=4;n++)for(let x=0;x<=n;x++)orb.push({x,y:n-x,n,N:2n**BigInt(n)*fact(x)*fact(n-x)});
const H=[[1n],[0n,2n],[-2n,0n,4n],[0n,-12n,0n,8n],[12n,0n,-48n,0n,16n]];
let poly=(a,b)=>{let p=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)p[i+j]+=a[i]*b[j];return p};
let bin=(n,k)=>fact(n)/fact(k)/fact(n-k);
// Integrate independent spectator w=x1+x2, preserving d=x1-x2. Explicit polynomial multiplication of (w+d)^a (w-d)^b.
let mono=Array.from({length:9},()=>Array(9));
for(let a=0;a<=8;a++)for(let b=0;b<=8;b++){
 let p=Array(a+b+1).fill(0n);
 for(let i=0;i<=a;i++)for(let j=0;j<=b;j++)p[i+j]+=bin(a,i)*bin(b,j)*(j%2?-1n:1n);
 mono[a][b]=p.map((v,k)=>(a+b-k)%2?[0n,1n]:rat(v*df(a+b-k-1),2n**BigInt(a+b)));
}
function densityProd(p,q){let out=Array.from({length:p.length+q.length-1},()=>[0n,1n]);for(let i=0;i<p.length;i++)for(let j=0;j<q.length;j++)if(p[i]&&q[j])for(let k=0;k<mono[i][j].length;k++)out[k]=add(out[k],mult([p[i]*q[j],1n],mono[i][j][k]));return out}
let pairs=[],ids=Array.from({length:15},()=>Array(15));for(let i=0;i<15;i++)for(let j=i;j<15;j++){ids[i][j]=ids[j][i]=pairs.length;pairs.push([poly(H[orb[i].x],H[orb[j].x]),poly(H[orb[i].y],H[orb[j].y])])}
const D=32768n,I=Array.from({length:120},()=>Array(120));let nint=0;
for(let i=0;i<120;i++)for(let j=i;j<120;j++){
 let x=densityProd(pairs[i][0],pairs[j][0]),y=densityProd(pairs[i][1],pairs[j][1]),z=[0n,1n];
 for(let a=0;a<x.length;a+=2)for(let b=0;b<y.length;b+=2)if(x[a][0]&&y[b][0]){
  // Weighted radial moment in d-plane, E_r r^(2k)= (2k-1)!!, angular E cos^(2p)sin^(2q)=(2p-1)!!(2q-1)!!/(2^k k!).
  let k=(a+b)/2;z=add(z,mult(mult(x[a],y[b]),rat(df(a+b-1)*df(a-1)*df(b-1),2n**BigInt(k)*fact(k))));
 }
 ck(D%z[1]===0n,'integral scale');I[i][j]=I[j][i]=z[0]*(D/z[1]);nint++;
}
const spin=i=>i>=15?1:0,sp=i=>i%15,ort=i=>orb[sp(i)],norm=i=>ort(i).N;
function pair(a,b,c,d){let r=0n;if(spin(a)===spin(c)&&spin(b)===spin(d))r+=I[ids[sp(a)][sp(c)]][ids[sp(b)][sp(d)]];if(spin(a)===spin(d)&&spin(b)===spin(c))r-=I[ids[sp(a)][sp(d)]][ids[sp(b)][sp(c)]];return r}
function state(q){return {q,mask:q.reduce((m,i)=>m+2**i,0),norm:String(q.reduce((n,i)=>n*norm(i),1n)),one:q.reduce((n,i)=>n+100*(ort(i).n+1),0)}}
function sign(ket,remove,insert){let occ=ket.slice(),sg=1n;for(let i of remove){let n=occ.indexOf(i);ck(n>=0,'remove');if(n%2)sg=-sg;occ.splice(n,1)}for(let i of insert){let n=occ.findIndex(x=>x>i);if(n<0)n=occ.length;ck(!occ.includes(i),'insert');if(n%2)sg=-sg;occ.splice(n,0,i)}return sg}
function pc(x){let n=0;while(x){x&=x-1;n++}return n}
function cell(A,B){
 let k=pc(A.mask^B.mask)/2;if(k>2)return [0n,0n];
 let rm=B.q.filter(i=>!(A.mask&(1<<i))), ins=A.q.filter(i=>!(B.mask&(1<<i))),same=B.q.filter(i=>A.mask&(1<<i)),N=same.reduce((n,i)=>n*norm(i),1n),v=0n,b=0n;
 if(k===0){for(let i=0;i<same.length;i++)for(let j=i+1;j<same.length;j++){let x=same[i],y=same[j];v+=pair(x,y,x,y)*(N/norm(x)/norm(y))}}
 if(k===1){let x=ins[0],y=rm[0],s=sign(B.q,[y],[x]);for(let c of same)v+=s*pair(x,c,y,c)*(N/norm(c));
 let o=ort(x),p=ort(y);if(spin(x)===spin(y)&&((o.x===p.x&&Math.abs(o.y-p.y)===2)||(o.y===p.y&&Math.abs(o.x-p.x)===2)))b=s*N*(o.n>p.n?o.N:p.N);
 }
 if(k===2)v=sign(B.q,rm,ins.slice().reverse())*N*pair(ins[0],ins[1],rm[0],rm[1]);
 return [v,b];
}
const old=base.states.map(s=>state(s.q.map(i=>i<10?i:i+5))),prev=priorReceipt.arms[0],prev2=nextReceipt.arms[0],q0=prev2.fit.q.map(BigInt),nz=q0.map((q,i)=>q?i:-1).filter(i=>i>=0),hf=old[0];
ck(old.length===610&&fit.omega===4&&fit.ratio.join()=='1,1','embed');
for(let i=0;i<610;i++)ck(old[i].norm===base.states[i].norm&&old[i].one===base.states[i].one,'norm embed');
let oldE=[],oldRef=new Map(base.entries.map(e=>[e.i+','+e.j,e]));
for(let i=0;i<610;i++)for(let j=0;j<=i;j++){let [v,b]=cell(old[i],old[j]);if(v||b||i===j){let e=oldRef.get(i+','+j);ck(e&&v*BigInt(base.D)===BigInt(e.v)*D&&b===BigInt(e.b),'old matrix');oldE.push({i,j,v:String(v),b:String(b)})}}
ck(oldE.length===12058,'old cells');for(let s of prev.extensionStates){let t=state(s.q);ck(JSON.stringify(t)===JSON.stringify(s),'retained state');old.push(t)}ck(old.length===738&&nz.length===416&&new Set(old.map(s=>s.mask)).size===738,'retained support');let retained=[];for(let i=610;i<738;i++)for(let j=0;j<=i;j++){let [v,b]=cell(old[i],old[j]);if(v||b||i===j)retained.push({i,j,v:String(v),b:String(b)})}ck(JSON.stringify(retained)===JSON.stringify(prev.extensionEntries),'retained entries');oldE.push(...retained);ck(oldE.length===16158,'retained count');for(let s of prev2.extensionStates){let t=state(s.q);ck(JSON.stringify(t)===JSON.stringify(s),'retained2 state');old.push(t)}ck(old.length===866&&new Set(old.map(s=>s.mask)).size===866,'retained2 support');let retained2=[];for(let i=738;i<866;i++)for(let j=0;j<=i;j++){let [v,b]=cell(old[i],old[j]);if(v||b||i===j)retained2.push({i,j,v:String(v),b:String(b)})}ck(JSON.stringify(retained2)===JSON.stringify(prev2.extensionEntries),'retained2 entries');oldE.push(...retained2);ck(oldE.length===21539,'retained2 count');let existing=new Set(old.map(s=>s.mask));
// Distinct fixed precision, floor/ceil alternating atan bounds and integer sqrt.
const R=10n**70n,T=10n**12n,F=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),C=(a,b)=>-F(-a,b);
function atan(d,n){let l=0n,u=0n;for(let i=0;i<n;i++){let den=BigInt(2*i+1)*d**BigInt(2*i+1),t=i%2?-R:R;l+=F(t,den);u+=C(t,den)}let rem=C(R,BigInt(2*n+1)*d**BigInt(2*n+1));return n%2?[l-rem,u]:[l,u+rem]}
function rt(a){let l=0n,h=R*4n;while(h-l>1n){let m=(l+h)>>1n;if(m*m<=a)l=m;else h=m}return l}
let a=atan(5n,60),b=atan(239n,30),plo=16n*a[0]-4n*b[1],phi=16n*a[1]-4n*b[0],kl=rt(2n*plo*R),ku=rt(2n*phi*R)+1n;
let combos=[];for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)for(let k=j+1;k<15;k++)combos.push([i,j,k]);
let pool=[],scans=0;
const scores=(v,b,s,w=true)=>({v:v*v,d:BigInt(s.norm)*BigInt(w?s.one-hf.one:1)});
for(let up of combos)for(let dn of combos){
 let p=up.concat(dn).filter(x=>x>=3).length,sh=up[2]>=10||dn[2]>=10,tag=p<=2&&sh?'shell4':p===3&&!sh?'triple3':null;if(!tag)continue;
 let s=state(up.concat(dn.map(i=>i+15))),v=0n,b=0n;if(existing.has(s.mask))continue;for(let i of nz){let [x,y]=cell(s,old[i]);v+=x*q0[i];b+=y*q0[i];scans++}
 ck(s.one-hf.one>=300&&s.one-hf.one<=800,'positive denom');
 pool.push({s,tag,v,b,A:scores(v,b,s),B:scores(v,b,s,false)});
}
let raws=pool.map(({s,tag,v,b})=>[s.mask,tag,s.norm,s.one,String(v),String(b)]);
ck(JSON.stringify(raws)===JSON.stringify(receipt.candidates),'all candidate components');
let eq=0;function sel(key){return pool.slice().sort((a,b)=>{let x=a[key],y=b[key],d=x.v*y.d-y.v*x.d;if(d>0n)return -1;if(d<0n)return 1;eq++;return a.s.mask-b.s.mask}).slice(0,256)}
let ranked=sel('B'),sels=[ranked.slice(0,128),ranked];ck(JSON.stringify(sels.map(a=>a.map(x=>x.s.mask)))===JSON.stringify(receipt.sels),'ranking');
function exact(states,entries,q){q=q.map(BigInt);let N=0n,A0=0n,B0=0n,V=0n;
 for(let i=0;i<states.length;i++){let w=q[i]**2n*BigInt(states[i].norm);N+=w;A0+=w*BigInt(states[i].one/100)}
 for(let {i,j,v,b}of entries){let w=q[i]*q[j]*(i===j?1n:2n);B0+=w*BigInt(b);V+=w*BigInt(v)}
 let h=4n*A0;ck(V>0n&&N>0n,'positive');let lo=F((h*D*R+V*kl)*T,N*D*R),hi=C((h*D*R+V*ku)*T,N*D*R);return Object.fromEntries(Object.entries({N,A0,B0,V,lo,hi}).map(([k,v])=>[k,String(v)]))
}
let prior=exact(old,oldE,prev2.fit.q);ck(JSON.stringify(prior)===JSON.stringify(receipt.priorExact),'prior exact');
let sup=old.concat(ranked.map(x=>x.s)),supEntries=[],attempts=0;for(let i=866;i<1122;i++)for(let j=0;j<=i;j++){attempts++;let [v,b]=cell(sup[i],sup[j]);if(v||b||i===j)supEntries.push({i,j,v:String(v),b:String(b)})}ck(attempts===254592,'attempts');let arms=sels.map((sel,k)=>{
 let ext=sel.map(x=>x.s),states=old.concat(ext),ex=[];
 ck(JSON.stringify(ext)===JSON.stringify(receipt.arms[k].extensionStates),'extension states');
 ex=supEntries.filter(e=>e.i<states.length);
 ck(JSON.stringify(ex)===JSON.stringify(receipt.arms[k].extensionEntries),'all ext entries');
 let entries=oldE.concat(ex),r=exact(states,entries,receipt.arms[k].fit.q);ck(JSON.stringify(r)===JSON.stringify(receipt.arms[k].exact),'arm exact');
 // Reproduce fixed 1200 normalized shift iterations with explicit symmetric sparse row lists and exact integer q compare within rounding.
 let ns=states.map(s=>Number(s.norm)),diag=states.map(s=>s.one/100*4),rows=states.map(()=>[]);
 for(let {i,j,v,b}of entries){let t=(Number(v)*Math.sqrt(2*Math.PI)/32768)/Math.sqrt(ns[i]*ns[j]);rows[i].push([j,t]);if(i!==j)rows[j].push([i,t])}
 let shift=Math.ceil(Math.max(...rows.map((r,i)=>r.reduce((a,[j,t])=>a+Math.abs(t),diag[i]))))+1;ck(shift===receipt.arms[k].fit.shift,'shift');
 let vec=Float64Array.from(states,(_,i)=>i<866?Number(q0[i])*Math.sqrt(ns[i])/Math.sqrt(Number(prior.N)):0);
 for(let it=0;it<1200;it++){let w=Float64Array.from(rows,(row,i)=>shift*vec[i]-row.reduce((s,[j,t])=>s+t*vec[j],diag[i]*vec[i]));let n=Math.sqrt(w.reduce((s,x)=>s+x*x,0));vec=Float64Array.from(w,x=>x/n)}
 let proposal=Array.from(vec,(v,i)=>Math.round(1e12*v/Math.sqrt(ns[i]))),delta=proposal.map((q,i)=>q-receipt.arms[k].fit.q[i]),maxDelta=Math.max(...delta.map(Math.abs));ck(maxDelta<=1,'proposal divergence');
 return {exact:r,extensionCells:ex.length,shift,maxProposalTickDelta:maxDelta,proposalDifferences:delta.filter(x=>x).length}
});
return {nint,oldCells:oldE.length,pool:pool.length,scans,nz:nz.length,ties:eq,prior,arms,ga:String(BigInt(prior.lo)-BigInt(arms[0].exact.hi)),gb:String(BigInt(prior.lo)-BigInt(arms[1].exact.hi)),matched:String(BigInt(arms[0].exact.lo)-BigInt(arms[1].exact.hi)),attempts,tags:receipt.tags,overlap:receipt.overlap,k:[String(kl),String(ku)]}
}
if(typeof module!=='undefined'&&require.main===module){let fs=require('fs'),r=f=>JSON.parse(fs.readFileSync(f));console.log(JSON.stringify(independently(r('prior-matrix.json'),r('prior-q.json')[7],r('prior-rows.json'),r('next-rows.json'),r('rows.json')),null,2))}
