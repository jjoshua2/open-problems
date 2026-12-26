function audit(P,saved,source){
const assert=(x,m)=>{if(!x)throw Error(m||'assert')},pop=x=>{let n=0;while(x){n++;x&=x-1}return n},D=[[1,0],[0,1],[-1,1],[-1,0],[0,-1],[1,-1]];
assert(source.pin===source.live&&source.pin==='c1c0c980b64033ddc8a6827650b743076d248ec4');let raw=JSON.parse(source.raw);assert(raw.instance_id==='Heisenberg/crossedruby_inf'&&raw.n_sites==='inf'&&raw.boundary==='TDL');
const M=n=>Array.from({length:n},()=>Array(n).fill(0)),mul=(a,b)=>a.map((r,i)=>r.map((_,j)=>r.reduce((s,x,k)=>s+x*b[k][j],0))),square=a=>mul(a,a),S=(a,b)=>a.map((r,i)=>r.map((x,j)=>x+b[i][j])),scale=(a,c)=>a.map(r=>r.map(x=>x*c));
function matrices(n,k,tets){let bits=Array.from({length:1<<n},(_,i)=>i).filter(x=>pop(x)===k).reverse(),ix=new Map(bits.map((x,i)=>[x,i])),dim=bits.length,H=M(dim),C=M(dim),K=M(dim);
let perm=[[0,1,2,1],[1,2,0,1],[2,0,1,1],[0,2,1,-1],[2,1,0,-1],[1,0,2,-1]];
for(let [col,m]of bits.entries())for(let t of tets){for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){let u=t[i],v=t[j],z=((m>>u^m>>v)&1)?-1:1;H[col][col]+=z;let f=m^(z===-1?((1<<u)|(1<<v)):0);K[ix.get(f)][col]++;if(z===-1)H[ix.get(f)][col]+=2}
for(let skip=0;skip<4;skip++){let tr=t.filter((_,a)=>a!==skip);for(let [a,b,c,eps]of perm){let xx=tr[a],yy=tr[b],zz=tr[c],y=m^(1<<xx)^(1<<yy);let sy=(m>>yy&1)?-1:1,sz=(m>>zz&1)?-1:1;if(ix.has(y))C[ix.get(y)][col]+=eps*sy*sz;}}
}
for(let i=0;i<dim;i++)for(let j=0;j<dim;j++){assert(C[i][j]%2===0);C[i][j]/=2}
for(let i=0;i<dim;i++)for(let j=0;j<dim;j++)assert(C[i][j]===-C[j][i]&&H[i][j]===H[j][i]);
return {dim,H,C,B:scale(square(C),-1),K};}
let p=[[0,1,2,3],[0,1,3,2],[0,2,1,3]],local=p.map(t=>matrices(4,2,[t])),K=local[0].K,P8=S(scale(K,6),scale(square(K),-1)),bs=local.map(x=>x.B),bsum=bs.reduce(S);
for(let i=0;i<6;i++)for(let j=0;j<6;j++)assert(bsum[i][j]===4*P8[i][j]);
for(let b of bs){let R=S(scale(P8,2),scale(b,-1)),r2=square(R);for(let i=0;i<6;i++)for(let j=0;j<6;j++)assert(R[i][j]===R[j][i]&&r2[i][j]===16*R[i][j]);}
function psd(A,den,scale0,reserve){let n=A.length,L=M(n);for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let z=A[i][j]/den-(i===j?reserve:0);for(let k=0;k<j;k++)z-=L[i][k]*L[j][k];if(i===j){assert(z>0,'cholesky proposal');L[i][i]=Math.sqrt(z)}else L[i][j]=z/L[j][j]}
let G=L.map((r,i)=>r.slice(0,i+1).map(x=>BigInt(Math.round(x*scale0)))),m=Array(n).fill(0n),sc=BigInt(scale0)**2n;
for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let z=0n;for(let k=0;k<=j;k++)z+=G[i][k]*G[j][k];let r=BigInt(A[i][j])*sc-BigInt(den)*z;if(i===j)m[i]+=r;else{let a=r<0n?-r:r;m[i]-=a;m[j]-=a}}
let v=m.reduce((a,b)=>a<b?a:b);assert(v>0n,'positive residual');return String(v)}
// canonical link from one of first three directions, reversal block swap.
function geom(X,Y){const m=(a,b)=>(a%b+b)%b,cell=(x,y)=>m(x,X)*Y+m(y,Y),site=(c,k)=>6*c+m(k,6),xy=c=>[Math.floor(c/Y),c%Y];let links=new Map,neighbors=Array.from({length:X*Y},()=>[]),edgeSet=new Map;
for(let c=0;c<X*Y;c++){let [x,y]=xy(c);for(let k=0;k<6;k++){let q=cell(x+D[k][0],y+D[k][1]);neighbors[c].push(q);if(k>=3)continue;let v=[site(c,k),site(c,k+1),site(q,k+3),site(q,k+4)],key=[c,q].sort((a,b)=>a-b).join(',');assert(!links.has(key));links.set(key,{v,count:0});for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){let e=[v[i],v[j]].sort((a,b)=>a-b).join(',');assert(!edgeSet.has(e));edgeSet.set(e,0)}}}
let faces=[],N=6*X*Y,siteCount=Array(N).fill(0);for(let t of links.values())for(let v of t.v)siteCount[v]++;assert(siteCount.every(n=>n===2));
for(let a=0;a<X*Y;a++)for(let b of neighbors[a])for(let c of neighbors[b]){if(!(a<b&&b<c&&neighbors[a].includes(c)))continue;let t=[[a,b],[a,c],[b,c]].map(pair=>links.get(pair.join(',')));assert(t.every(Boolean));let v=[...new Set(t.flatMap(x=>x.v))];assert(v.length===9);let tt=t.map(x=>x.v.map(z=>v.indexOf(z)));faces.push({cells:[a,b,c],tets:tt,v});for(let x of t){x.count++;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){let e=[x.v[i],x.v[j]].sort((a,b)=>a-b).join(',');edgeSet.set(e,edgeSet.get(e)+1)}}}
assert(faces.length===N/3&&links.size===N/2&&edgeSet.size===3*N&&[...links.values()].every(x=>x.count===2)&&[...edgeSet.values()].every(x=>x===2));
return {X,Y,N,faces,edges:edgeSet.size}}
let covers=[],gs=[];for(let [X,Y]of [[4,4],[6,8],[10,6],[12,8],[18,12],[24,20]]){let g=geom(X,Y);covers.push({X,Y,N:g.N,faces:g.faces.length,edges:g.edges});gs.push(g)}
let g=gs[0],reps=g.faces.filter(f=>f.cells.includes(0)),classes=new Map;
for(let f of reps){let d=f.tets.map(t=>t.map(v=>f.tets.filter(u=>u.includes(v)).length)).map(x=>x.join('')).sort().join(',');if(!classes.has(d))classes.set(d,f)}
// Exact PSD on every incident face of 0, six faces (all translations/orientations).
let psds=[];for(let f of reps){let {H,B,dim}=matrices(9,5,f.tets);assert(dim===126);let geo=B.map((r,i)=>r.map((v,j)=>(i===j?3911*2304:0)-100000*v)),tilt=H.map((r,i)=>r.map((v,j)=>7500*v-625*B[i][j]+(i===j?114792:0)));psds.push({cells:f.cells,geo:psd(geo,230400000,2**28,0.000002),tilt:psd(tilt,30000,2**24,0.00002)})}assert(reps.length===6);
const gcd=(a,b)=>{a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a||1n},Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let d=gcd(a,b);return[a/d,b/d]},pr=s=>Q(...String(s).split('/')),add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mulq=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],min=(a,b)=>cmp(a,b)<0n?a:b,fmt=a=>a.join('/'),eq=(a,b)=>cmp(a,b)===0n,up=a=>String((a[0]*10n**12n+a[1]-1n)/a[1]),down=a=>String(a[0]*10n**12n/a[1]);
let U=pr(P.U),MU=pr(P.MU),G=Q(3911,100000);assert(eq(MU,add(Q(3),mulq(Q(4),U)))&&eq(U,Q(-493540241,1000000000)));let rows=[];
for(let [i,r]of P.rows.entries()){let t=pr(r.T),mu=pr(r.mu_upper),old=min(G,mulq(mu,Q(1,32))),cap=min(G,add(mulq(mu,Q(1,32)),Q(-421,30000))),plainMu=min(Q(3),add(MU,mulq(t,Q(14,5)))),plain=min(G,add(mulq(plainMu,Q(1,32)),Q(-421,30000))),loc=mulq(pr(r.p1_lower),Q(1,8)),s=saved[i];let st=cmp(cap,old)<0n,eg=cmp(cap,plain)<0n,re=st&&cmp(plain,old)>=0n;assert(eq(old,pr(s.old_cap))&&eq(cap,pr(s.new_cap))&&eq(plain,pr(s.plain_cap))&&eq(loc,pr(s.local_sum_lower))&&up(cap)===s.new_up12&&down(loc)===s.local_sum_down12&&st===s.strict&&eg===s.entropy_gain&&re===s.rescue&&cmp(loc,Q(0))>0n);rows.push({T:r.T,old:fmt(old),new:fmt(cap),local:fmt(loc),strict:st,entropyGain:eg,rescue:re})}
assert(rows.length===15&&rows.filter(x=>x.strict).length===9&&rows.filter(x=>x.entropyGain).length===8&&rows.filter(x=>x.rescue).length===1);return{local:{sumIdentity:true,psd:true},covers,psds,rows};
}
if(typeof require!=='undefined'&&require.main===module){const fs=require('fs');console.log(JSON.stringify(audit(...process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')))),null,2))}
