
function directional(geom,rat){
 const {full,filter}=new Function(geom)(),S=1n<<90n,assert=(x,m)=>{if(!x)throw Error(m)},ceil=(a,b)=>a>=0n?(a+b-1n)/b:-((-a)/b),floor=(a,b)=>-ceil(-a,b);
 const par=new Uint8Array(1<<19);for(let i=1;i<par.length;i++)par[i]=par[i>>1]^(i&1);
 const cols={4:[0,1,2,3],6:[1,2,3,4],11:[2,3,7,8]};
 function build(L,split){let N=L*L,t=filter(L,full(L),cols[L]);return t.map(v=>({k:split&&v.k===0&&v.ids[1]-v.ids[0]===L&&!cols[L].includes(v.ids[0]%L)?15:v.k,ids:v.ids}))}
 function stages(L,terms,compile=false){let N=L*L,end=Array.from({length:N},()=>[]),last=Array.from({length:N},(_,i)=>i);for(let t of terms){let e=Math.max(...t.ids);end[e].push(t);for(let i of t.ids)last[i]=Math.max(last[i],e)}let F=[],st=[],sum=0,peak=0;for(let i=0;i<N;i++){F.push(i);let masks=end[i].map(t=>({k:t.k,mask:t.ids.reduce((m,j)=>m|(1<<F.indexOf(j)),0),ids:t.ids})),size=2**F.length,keep=F.map((v,j)=>last[v]>i?j:-1).filter(j=>j>=0),dest=compile?new Uint32Array(size):null;if(compile){for(let a=0;a<size;a++)for(let k=0;k<keep.length;k++)dest[a]|=((a>>keep[k])&1)<<k;st.push({size,masks,dest,out:2**keep.length})}sum+=size;peak=Math.max(peak,F.length);F=F.filter(j=>last[j]>i)}return {st,peak,sum}}
 const geometry=[];for(let L of [4,6,11]){const t=build(L,false),s=stages(L,t),ts=build(L,true),ss=stages(L,ts),exist=new Set(t.filter(x=>x.k===2).map(x=>x.ids.join(","))),missing=[];for(let i=0;i<L*(L-2);i++)if(!exist.has(i+","+(i+2*L)))missing.push([i,i+2*L]);const elig=missing.filter(ids=>stages(L,[...t,{k:2,ids}]).peak<=s.peak);geometry.push({L,width:s.peak,visits:s.sum,split:ts.filter(x=>x.k===15).length,newWidth:ss.peak,newVisits:ss.sum,missing:missing.length,eligible:elig});assert(s.peak===ss.peak&&s.sum===ss.sum,"structure")}
 function energy(L,x){
 let ts=build(L,true),{st,peak,sum}=stages(L,ts,true),H=4n,N=L*L,B=2*L*(L-1),rs=[...rat,[143*x,126000]].map(([p,q])=>{p=BigInt(p);q=BigInt(q);return {p2:p*p,q2:q*q,pq:p*q,den:(p>q?p:q)**2n}});
 // per-stage exact weight numerator and positive constant denom, and aligned NN count
 for(let s of st){s.denom=s.masks.reduce((v,t)=>v*rs[t.k].den,1n);s.raw=Array(s.size);s.aligned=new Uint8Array(s.size);for(let a=0;a<s.size;a++){let raw=1n,A=0;for(let t of s.masks){let bit=par[a&t.mask],r=rs[t.k];raw*=bit?r.q2:r.p2;if((t.k===0||t.k===15)&&!bit)A++}s.raw[a]=raw;s.aligned[a]=A}}
 function calc(hole=-1,diag=false){let l=[S],u=[S],ml=[0n],mu=[0n];for(let s of st){let aL=Array(s.out).fill(0n),aU=aL.slice(),mL=aL.slice(),mU=aL.slice(),remove=hole===-1?[]:s.masks.filter(t=>t.ids.includes(hole)),den=s.denom*2n;for(let a=0;a<s.size;a++){
 let z=s.raw[a];for(const t of remove){let r=rs[t.k];z=z/(par[a&t.mask]?r.q2:r.p2)*r.pq}
 let old=a&(l.length-1),dest=s.dest[a];let al=l[old]*z,au=u[old]*z; // exact rational per branch, scale stays fixed, average birth
 aL[dest]+=al/den;aU[dest]+=ceil(au,den);
 if(diag){let c=BigInt(s.aligned[a]);mL[dest]+=(ml[old]+c*l[old])*z/den;mU[dest]+=ceil((mu[old]+c*u[old])*z,den)}
 }l=aL;u=aU;ml=mL;mu=mU; }return {l:l[0],u:u[0],ml:ml[0],mu:mu[0]}}
 let Z=calc(-1,true),reps=new Map;for(let i=0;i<N;i++){let r=i/L|0,c=i%L,j=Math.min(r,L-1-r)*L+Math.min(c,L-1-c);reps.set(j,(reps.get(j)||0)+1)}let xl=0n,xu=0n,holes=[];for(let [i,m] of reps){let a=calc(i);xl+=BigInt(m)*a.l;xu+=BigInt(m)*a.u;holes.push({i,m,l:String(a.l),u:String(a.u)})}
 assert(Z.l>0n,"norm"); // E=B−2 A/Z−h X/Z, both amplitudes nonnegative
 let lo=BigInt(B)*10n**16n-ceil((2n*Z.mu+H*xu)*10n**16n,Z.l),hi=BigInt(B)*10n**16n-floor((2n*Z.ml+H*xl)*10n**16n,Z.u);
 lo=floor(lo,BigInt(N));hi=ceil(hi,BigInt(N));return {L,x,peak,sum,B,Z:[String(Z.l),String(Z.u)],A:[String(Z.ml),String(Z.mu)],X:[String(xl),String(xu)],holes,E16:[String(lo),String(hi)]}
 }
 const results=[energy(4,1000),energy(4,998)];for(let x of [1000,998,1002,996,1004])results.push(energy(6,x));
 assert(JSON.stringify(results[0].E16)===JSON.stringify(results[1].E16),"L4 absent");return {geometry,results}
}

if(typeof module==='object')module.exports=directional;
