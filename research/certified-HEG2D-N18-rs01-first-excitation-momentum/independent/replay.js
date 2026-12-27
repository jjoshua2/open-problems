function constantsPlanar(){
const S=10n**12n,P=10n**60n,C=(a,b)=>(a+b-1n)/b;
function atan(d){let lo=0n,hi=0n;for(let j=0;j<240;j++){let den=BigInt(2*j+1)*d**BigInt(2*j+1),l=P/den,u=C(P,den);if(j%2){lo-=u;hi-=l}else{lo+=l;hi+=u}}hi+=C(P,481n*d**481n);return[lo,hi]}
let A=atan(2n),B=atan(3n),pl=4n*(A[0]+B[0]),pu=4n*(A[1]+B[1]);function root(n){let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
let l=root(18n*pl*P),u=root(18n*pu*P)+1n,k=100n*pl*S/(9n*P),vl=10n*S*P/u,vu=C(10n*S*P,l),self=-C(9n*3900264921n*vu,1000000000n),a=k*4n/5n,b=5n*2582766000000n,lo=770n*S,hi=794426631497302n,U=722497440170394n,L=721690000000000n,Uex=794326631497302n;
return Object.fromEntries(Object.entries({pl,pu,k,vl,vu,self,a,b,Q28:28n*a+b,Q29:29n*a+b,hi,lo,U,L,Uex,lowerGap:lo-U,upperGap:Uex-L,hiGuard:28n*a+b-hi}).map(([k,v])=>[k,String(v)]))
}

function planarCensus(){
const norm=v=>v[0]**2+v[1]**2,V=[];for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++)V.push([x,y]);
const byK={};function dfs(i,A,K){if(A.length===9){(byK[K]??=[]).push(A.map(j=>V[j]));return;}for(let j=i;j<=V.length-9+A.length;j++){let k=K+norm(V[j]);if(k<=15)dfs(j+1,[...A,j],k)}}dfs(0,[],0);
const groups={},mom=(A,B)=>[0,1].map(j=>A.reduce((s,x)=>s+x[j],0)+B.reduce((s,x)=>s+x[j],0)).join(',');
for(let K=24;K<=27;K++)for(let a of Object.keys(byK).map(Number))if(byK[K-a])for(let A of byK[a])for(let B of byK[K-a]){const m=mom(A,B);(groups[K]??={})[m]??=[];groups[K][m].push([A,B])}
const key=ds=>ds.map(a=>a.map(p=>p.join(',')).sort().join(';')).join('|');let summaries={};
for(let [K,gs] of Object.entries(groups)){let sets=Object.fromEntries(Object.entries(gs).map(([m,d])=>[m,new Set(d.map(key))])),orbits={},maps=0;for(let [m,ds] of Object.entries(gs)){let sh=m.split(',').map(Number).map(Math.abs).sort((a,b)=>b-a).join(',');let x=orbits[sh]??=[0,ds.length];if(x[1]!==ds.length)throw Error('dimensions');x[0]++;for(let sw of [0,1])for(let a of [-1,1])for(let b of [-1,1]){let f=v=>[a*v[sw],b*v[1-sw]],tar=sets[f(m.split(',').map(Number)).join(',')];for(let ds0 of ds){if(!tar?.has(key(ds0.map(sp=>sp.map(f)))))throw Error('D4');maps++}}}summaries[K]={orbits,maps,count:Object.values(gs).reduce((s,x)=>s+x.length,0),sectors:Object.keys(gs).length}}
return {groups,summaries,byK:Object.fromEntries(Object.entries(byK).map(([k,v])=>[k,v.length]))}
}
function alternatePlanar(census,R=8){
const B=2*R+1,N=B*B,S=10n**18n,T=10n**6n,F=(n,d)=>n/d-(n<0n&&n%d?1n:0n),C=(n,d)=>-F(-n,d),abs=n=>n<0n?-n:n,max=(a,b)=>a>b?a:b,min=(a,b)=>a<b?a:b,isqrt=n=>{if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}},k=34906585039886n,vl=1329807601338n,vu=1329807601339n,self=-46679417452635n,a=27925268031908n,b=12913830000000n;
const vals=[770000000000000n,794426631497302n],norm=v=>v[0]**2+v[1]**2,dist=(v,w)=>norm([v[0]-w[0],v[1]-w[1]]),pack=x=>String.fromCharCode(...x);
const orb=[];for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let s=0;s<2;s++)orb.push({s,v:[x,y],K:x*x+y*y});const id=(v,s)=>2*((v[0]+R)*B+v[1]+R)+s;
const rad=new Map;function interval(d){if(!rad.has(d)){if(d<=0)throw Error('zero');let z=isqrt(BigInt(d)*S*S);rad.set(d,[F(vl*T*S,z+1n),C(vu*T*S,z)])}return rad.get(d)}
// alternate calculation by accumulating both oriented direct terms. Spatial-interleaved descending spin-orbital order.
const outputs=new Map;function pair(p,q){let key=p*orb.length+q;if(outputs.has(key))return outputs.get(key);let u=orb[p],v=orb[q],sx=u.v[0]+v.v[0],sy=u.v[1]+v.v[1],rec=new Map;
for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++){
let z=sx-x,w=sy-y;if(Math.abs(z)>R||Math.abs(w)>R)continue;
let c=id([x,y],u.s),d=id([z,w],v.s);if(c===d||c===p||c===q||d===p||d===q)continue;
let lo=Math.min(c,d),hi=Math.max(c,d),ky=lo*orb.length+hi,t=rec.get(ky)??{lo,hi,terms:new Map};
let D=dist(u.v,[x,y]);if(!D)throw Error('zero');t.terms.set(D,(t.terms.get(D)??0)+(c<d?1:-1));rec.set(ky,t)}
for(let t of rec.values()){t.L=0n;t.U=0n;for(let [d,s] of t.terms){let [l,h]=interval(d);if(s>0){t.L+=BigInt(s)*l;t.U+=BigInt(s)*h}else if(s<0){t.L+=BigInt(s)*h;t.U+=BigInt(s)*l}}}
outputs.set(key,rec);return rec
}
function tails(K,c,d,E){let z=0n,den=K=>a*K+b-E;for(let m=BigInt(R+1-c);m<=128n;m++){let D=den(BigInt(K)+2n*m*m-BigInt(d)*m);if(D<=0n||4n*m<BigInt(d))throw Error('tail guard');z+=C(8n*vu*vu*T,m*D)}if(den(BigInt(K)+2n*129n**2n-BigInt(d)*129n)<a*129n**2n||258n<BigInt(d))throw Error('integral guard');return z+C(4n*vu*vu*T,a*128n**2n)}
let out=[];
for(let [K,groups] of Object.entries(census.groups))if(+K>=26)for(let [m,ds] of Object.entries(groups))if(m===m.split(',').map(Number).map(Math.abs).sort((a,b)=>b-a).join(',')){
let n=ds.length,parents=ds.map(x=>x.flatMap((A,s)=>A.map(v=>id(v,s))).sort((a,b)=>b-a)),pi=new Map(parents.map((A,i)=>[pack(A),i])),kids=new Map,cores=new Map,diag=[],H=Array.from({length:n},()=>Array(n).fill(null)),zero=0,links=0,inner=0;
for(let i=0;i<n;i++){
let P=parents[i],occ=new Set(P),d=(k*BigInt(K)+self)*T;
for(let j=0;j<18;j++)for(let l=j+1;l<18;l++){
 let p=P[l],q=P[j],u=orb[p],v=orb[q],core=P.filter((_,z)=>z!==j&&z!==l),key=pack(core),sg=(l+j)%2?-1:1,D=dist(u.v,v.v),c=Math.max(...u.v.map(Math.abs),...v.v.map(Math.abs)),h=isqrt(4n*BigInt(D)),d0=Number(h*h===4n*BigInt(D)?h:h+1n);
 if(u.s===v.s)d-=interval(D)[1];
 (cores.get(key)??(cores.set(key,[]),cores.get(key))).push({i,c,d0});
 for(let r of pair(p,q).values()){
   if(occ.has(r.lo)||occ.has(r.hi))continue;if(!r.L&&!r.U){zero++;continue}
   let child=core.slice(),sign=sg;for(let x of [r.hi,r.lo]){let at=child.findIndex(y=>y<x);if(at<0)at=child.length;if(at%2)sign=-sign;child.splice(at,0,x)}
   let L=sign>0?r.L:-r.U,U=sign>0?r.U:-r.L,ky=pack(child),j2=pi.get(ky);
   if(j2!==undefined){if(H[i][j2])throw Error('duplicate H');H[i][j2]=[L,U];inner++;continue}
   let kc=Number(K)-u.K-v.K+orb[r.lo].K+orb[r.hi].K;if(kc<Number(K)+2||(kc-Number(K))%2)throw Error('Q parity');
   let t=kids.get(ky)??{kc,V:[]};if(t.kc!==kc||t.V.some(z=>z.i===i))throw Error('duplicate Q');t.V.push({i,L,U});kids.set(ky,t);links++;
 }
}
diag.push(d);
}
for(let E of vals){
let GL=Array.from({length:n},()=>Array(n).fill(0n)),GU=Array.from({length:n},()=>Array(n).fill(0n)),tailRow=Array(n).fill(0n),cache=new Map;
for(let core of cores.values()){let w=core.map(x=>{let ky=x.c+':'+x.d0;if(!cache.has(ky))cache.set(ky,tails(Number(K),x.c,x.d0,E));return cache.get(ky)});for(let i=0;i<core.length;i++)for(let j=0;j<core.length;j++)tailRow[core[i].i]+=max(w[i],w[j])}
for(let {kc,V} of kids.values()){let den=(a*BigInt(kc)+b-E)*T;if(den<=0n)throw Error('D');for(let x of V)for(let y of V){let v=[x.L*y.L,x.L*y.U,x.U*y.L,x.U*y.U];GL[x.i][y.i]+=F(v.reduce(min),den);GU[x.i][y.i]+=C(v.reduce(max),den)}}
let g=[],d=[];for(let i=0;i<n;i++){let z=diag[i]-E*T-GU[i][i]-tailRow[i];d.push(z);for(let j=0;j<n;j++)if(i!==j){let [l,h]=H[i][j]??[0n,0n],[l2,h2]=H[j][i]??[0n,0n];if(l!==l2||h!==h2||GL[i][j]!==GL[j][i]||GU[i][j]!==GU[j][i])throw Error('Hermiticity');z-=max(abs(l-GU[i][j]),abs(h-GL[i][j]))}g.push(z)}
out.push({K,m,E:String(E),n,kids:kids.size,links,inner,zero,cores:cores.size,diag:diag.map(String),tail:tailRow.map(String),minDiag:String(d.reduce(min)),minGersh:String(g.reduce(min)),pass:g.every(v=>v>0n)})
}
}
return out
}
console.log(constantsPlanar());
const c=planarCensus();console.log(c.summaries,c.byK);
console.log(alternatePlanar(c));