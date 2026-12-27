function shellCensus(){
const v=[],norm=x=>x.reduce((s,y)=>s+y*y,0);for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++)for(let z=-1;z<=1;z++)v.push([x,y,z]);
let byK=new Map;function comb(start,list,K){if(list.length===7){if(K>=6&&K<=8){let z=byK.get(K)||[];z.push(list.map(i=>v[i]));byK.set(K,z)}return}for(let i=start;i<=v.length-7+list.length;i++){let t=K+norm(v[i]);if(t<=8)comb(i+1,[...list,i],t)}}comb(0,[],0);
const mom=(a,b)=>[0,1,2].map(i=>a.reduce((s,p)=>s+p[i],0)+b.reduce((s,p)=>s+p[i],0)).join(',');
let byTotal={};for(let K=13;K<=14;K++){let map=new Map;for(let [j,A] of byK){let B=byK.get(K-j);if(!B)continue;for(let a of A)for(let b of B){let m=mom(a,b),d=map.get(m)||[];d.push([a,b]);map.set(m,d)}}byTotal[K]=map}
return {byK,byTotal}}


function d14compute(sec,r,E,R,requested){
const B=2*R+1,N=B**3,S=10n**12n,P=1000000n,F=(a,b)=>a/b-(a<0n&&a%b?1n:0n),C=(a,b)=>a/b+(a>0n&&a%b?1n:0n),abs=x=>x<0n?-x:x,k=F(130773167904650n,r*r),vl=F(819303063920n,r),vu=C(819303063925n,r),self=F(-51120767329625n,r),a=F((20n-r)*k,20n),b=F(-402003n*20n*S,500000n*r),dK=K=>a*BigInt(K)+b-E;
const norm=v=>v.reduce((t,x)=>t+x*x,0),sub=(a,b)=>a.map((x,i)=>x-b[i]),add=(a,b)=>a.map((x,i)=>x+b[i]),pk=v=>v.join(",");
let coords=[],spin=[],nn=[],low=[];for(let s=0;s<2;s++)for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let z=-R;z<=R;z++){coords.push([x,y,z]);spin.push(s);nn.push(x*x+y*y+z*z);low.push(Math.max(Math.abs(x),Math.abs(y),Math.abs(z))<=1)}
const enc=(p,s)=>s*N+(p[0]+R)*B*B+(p[1]+R)*B+p[2]+R,key=p=>String.fromCharCode(...p),lowIds=[[],[]];for(let q=0;q<coords.length;q++)if(low[q])lowIds[spin[q]].push(q);
let hhCache=new Map,hhOut=new Map,call=0,cacheHits=0;
function coef(p,q,u,w){let d1=norm(sub(coords[u],coords[p]));if(!d1)throw Error("zero d");if(spin[p]!==spin[q])return[1,d1];let d2=norm(sub(coords[u],coords[q]));if(!d2)throw Error("zero ex");return[d2-d1,d1*d2]}
function highOutputs(p,q){let ky=String.fromCharCode(p,q),v=hhOut.get(ky);if(v)return v;let s=add(coords[p],coords[q]),outs=[];for(let u=spin[p]*N;u<(spin[p]+1)*N;u++){if(low[u])continue;let w=sub(s,coords[u]);if(w.some(x=>Math.abs(x)>R))continue;let v=enc(w,spin[q]);if(low[v]||u>=v)continue;let [n,d]=coef(p,q,u,v);if(!n)continue;let K=14-nn[p]-nn[q]+nn[u]+nn[v];if(K<16||K%2)throw Error("high child K");outs.push([u,v,K,n,d])}hhOut.set(ky,outs);return outs}
function kernel(p,q,u,w){let l=String.fromCharCode(p,q),m=String.fromCharCode(u,w),ky=l<m?l+m:m+l;if(hhCache.has(ky)){cacheHits++;return hhCache.get(ky)}call++;
 if(spin[p]!==spin[u]||spin[q]!==spin[w]||pk(add(coords[p],coords[q]))!==pk(add(coords[u],coords[w]))||nn[p]+nn[q]!==nn[u]+nn[w])throw Error("incompatible spectator group");
 let lo=0n,hi=0n,count=0;
 for(let [c,e,K,n,d] of highOutputs(p,q)){let [v,x]=coef(u,w,c,e);if(!v)continue;let num=vu*vu*BigInt(n)*BigInt(v)*P,den=dK(K)*BigInt(d)*BigInt(x);if(den<=0n)throw Error("Q");lo+=F(num,den);hi+=C(num,den);count++}
 let ret={lo,hi,count};hhCache.set(ky,ret);return ret}
function tailPerPair(cc){let sum=0n;for(let m=BigInt(R);m<=64n;m++){let K=14n+2n*m*m-BigInt(cc)*m;if(K<16n)K=16n;let den=dK(K);if(den<=0n)throw Error("tail guard");sum+=C(vu*vu*BigInt(24n*m*m+2n)*P,m**4n*den)}if(2n*dK(14n+2n*65n**2n-BigInt(cc)*65n)<a*65n**2n)throw Error("tail integration");return sum+C(vu*vu*52n*P,3n*a*64n**3n)}const tp=tailPerPair(6),tcache=new Map();function refined(u,v){let d=norm(sub(coords[u],coords[v])),cc=0;while(cc*cc<4*d)cc++;if(!tcache.has(cc))tcache.set(cc,tailPerPair(cc));return tcache.get(cc)}
function run(sh){const ds=sec.get(sh),parents=ds.map(o=>o.flatMap((v,s)=>v.map(p=>enc(p,s))).sort((a,b)=>a-b)),n=parents.length,pMap=new Map(parents.map((p,i)=>[key(p),i])),groups=new Map,weights=Array(n).fill(0),wTail=Array(n).fill(0n),children=new Map,diag=[],H=Array.from({length:n},()=>Array(n).fill(null)),GL=Array.from({length:n},()=>Array(n).fill(0n)),GU=Array.from({length:n},()=>Array(n).fill(0n));let links=0,inside=0,excludedHF=0,highLinks=0,groupPairs=0,K16=0;
for(let i=0;i<n;i++){
 let p=parents[i],occ=new Set(p),di=14n*k*P+self*P;
 if(p.reduce((s,i)=>s+nn[i],0)!==14||pk(p.reduce((s,i)=>add(s,coords[i]),[0,0,0]))!==sh)throw Error("bad parent");
 for(let j=0;j<14;j++)for(let l=j+1;l<14;l++){
  let u=p[j],v=p[l],s0=((j+l-1)%2?-1:1),spect=p.filter((_,x)=>x!==j&&x!==l),gkey=key(spect),group=groups.get(gkey);if(!group){group=[];groups.set(gkey,group)}group.push({i,u,v,s0});
  if(spin[u]===spin[v])di-=C(vu*P,BigInt(norm(sub(coords[u],coords[v]))));
  let sum=add(coords[u],coords[v]),cand=new Set(lowIds[spin[u]]);
  for(let e of lowIds[spin[v]]){let q=sub(sum,coords[e]);if(q.some(x=>Math.abs(x)>R))continue;cand.add(enc(q,spin[u]))}
  for(let c of cand){if(occ.has(c))continue;let w=sub(sum,coords[c]);if(w.some(x=>Math.abs(x)>R))continue;let e=enc(w,spin[v]);if(c>=e||occ.has(e))continue;if(!low[c]&&!low[e])throw Error("partition");let [num,den]=coef(u,v,c,e);if(!num)continue;let ch=spect.slice(),sg=s0;for(let x of [e,c]){let t=ch.findIndex(y=>y>x);if(t<0)t=ch.length;if(t%2)sg=-sg;ch.splice(t,0,x)}num*=sg;let code=key(ch),ji=pMap.get(code);
  if(ji!==undefined){if(H[i][ji]!==null)throw Error("duplicate internal");H[i][ji]=[num,den];inside++;continue}
  let K=14-nn[u]-nn[v]+nn[c]+nn[e];if(K===12){if(sh!=="0,0,0")throw Error("HF mismatch");excludedHF++;continue}
  if(K<16||K%2)throw Error("Q K");let z=children.get(code);if(!z){z={K,vs:[]};children.set(code,z)}if(z.K!==K||z.vs.some(t=>t[0]===i))throw Error("child duplicate");z.vs.push([i,num,den]);links++;if(K===16)K16++;
  }
 }diag.push(di)
}
for(let group of groups.values()){
 for(let e of group){weights[e.i]+=group.length;wTail[e.i]+=BigInt(group.length)*refined(e.u,e.v)}
 for(let j=0;j<group.length;j++){let x=group[j];for(let l=j;l<group.length;l++){let y=group[l],w=kernel(x.u,x.v,y.u,y.v),sg=x.s0*y.s0,lo=sg>0?w.lo:-w.hi,hi=sg>0?w.hi:-w.lo;GL[x.i][y.i]+=lo;GU[x.i][y.i]+=hi;if(j!==l){GL[y.i][x.i]+=lo;GU[y.i][x.i]+=hi}groupPairs++;if(j===l)highLinks+=w.count}}
}
for(let z of children.values()){let d=dK(z.K);for(let [i,x,m] of z.vs)for(let [j,y,n0] of z.vs){let num=vu*vu*BigInt(x)*BigInt(y)*P,q=d*BigInt(m)*BigInt(n0);GL[i][j]+=F(num,q);GU[i][j]+=C(num,q)}}
let margin=[],diagLo=[],matrix=Array.from({length:n},()=>Array(n).fill(0n));for(let i=0;i<n;i++){let d=diag[i]-E*P-GU[i][i]-wTail[i];diagLo.push(d);let sum=d,rad=0n;for(let j=0;j<n;j++){if(i===j)continue;let [u,v]=H[i][j]||[0,1],[x,y]=H[j][i]||[0,1];if(u*y!==x*v||GL[i][j]!==GL[j][i]||GU[i][j]!==GU[j][i])throw Error("Hermitian");let lo=F(BigInt(u)*(u<0?vu:vl)*P,BigInt(v))-GU[i][j],hi=C(BigInt(u)*(u<0?vl:vu)*P,BigInt(v))-GL[i][j];sum-=abs(lo)>abs(hi)?abs(lo):abs(hi);let m=F(lo+hi,2n);rad+=abs(lo-m)>abs(hi-m)?abs(lo-m):abs(hi-m);matrix[i][j]=m;}margin.push(sum);matrix[i][i]=d-rad}
let min=margin.reduce((x,y)=>x<y?x:y),mnD=diagLo.reduce((x,y)=>x<y?x:y);return {sh,n,children:children.size,links,inside,excludedHF,K16,groups:groups.size,groupPairs,highLinks,maxWeight:Math.max(...weights),maxGroup:Math.max(...[...groups.values()].map(x=>x.length)),cache:hhCache.size,cacheHits,tailPerPair:String(tp),minDiag:String(mnD),minGersh:String(min),badRows:margin.filter(x=>x<=0n).length,maxTail:String(wTail.reduce((a,b)=>a>b?a:b)),matrix:matrix.map(r=>r.map(String)),margins:margin.map(String)}
}
return requested.map(sh=>{let out=run(sh);return out})
}

function congruence(r){let matrix=r.matrix.map(z=>z.map(BigInt)),n=r.n,S=10n**18n,abs=n=>n<0n?-n:n;let M=matrix.map(r=>Float64Array.from(r,x=>Number(x)/Number(S))),L=Array.from({length:n},()=>new Float64Array(n)),perm=Array.from({length:n},(_,i)=>i),piv=[],psd=true,neg=0;
for(let i=0;i<n;i++){let j=i;for(let k=i+1;k<n;k++)if(Math.abs(M[k][k])>Math.abs(M[j][j]))j=k;if(i!==j){[M[i],M[j]]=[M[j],M[i]];[L[i],L[j]]=[L[j],L[i]];[perm[i],perm[j]]=[perm[j],perm[i]];for(let k=0;k<n;k++){let t=M[k][i];M[k][i]=M[k][j];M[k][j]=t}}let d=M[i][i];if(!Number.isFinite(d)||d===0){psd=false;break}piv.push(d);if(d<0){neg++;psd=false}L[i][i]=1;for(let j=i+1;j<n;j++)L[j][i]=M[j][i]/d;for(let j=i+1;j<n;j++)for(let k=j;k<n;k++){M[k][j]-=L[j][i]*L[k][i]*d;M[j][k]=M[k][j]}}
let exact=null;if(piv.length===n){const Q=2n**40n,sc=Number(Q),B0=Array.from({length:n},()=>new Float64Array(n)),B=Array.from({length:n},()=>Array(n).fill(0n));for(let i=0;i<n;i++){B0[i][i]=1;B[i][i]=Q;for(let j=0;j<i;j++){let z=0;for(let k=j;k<i;k++)z+=L[i][k]*B0[k][j];B0[i][j]=-z;let q=Math.round(-z*sc);if(!Number.isSafeInteger(q))throw Error('overflow');B[i][j]=BigInt(q)}}let AP=perm.map(i=>perm.map(j=>matrix[i][j])),BA=Array.from({length:n},()=>Array(n).fill(0n));for(let i=0;i<n;i++)for(let j=0;j<n;j++){let z=0n;for(let k=0;k<=i;k++)z+=B[i][k]*AP[k][j];BA[i][j]=z}
let dd=Array(n).fill(0n),rr=Array(n).fill(0n);for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let z=0n;for(let k=0;k<=j;k++)z+=BA[i][k]*B[j][k];if(i===j)dd[i]=z;else{rr[i]+=abs(z);rr[j]+=abs(z)}}let mm=dd.map((x,i)=>abs(x)-rr[i]),min=mm.reduce((a,b)=>a<b?a:b),nneg=dd.filter(x=>x<0n).length;exact={pass:min>0n,neg:nneg,min:String(min),den:String(S*Q*Q),diag:dd.map(String),radii:rr.map(String),perm};psd=exact.pass&&nneg===0}return exact}

function gramPSD(r){
const n=r.n,S=10n**18n,Q=2**32,BB=65536,B=BigInt(BB),QQ=BigInt(Q)**2n,A=r.matrix.map(a=>a.map(BigInt)),ck=(x,m)=>{if(!x)throw Error(m)},ab=x=>x<0n?-x:x;
let L=Array.from({length:n},()=>new Float64Array(n)),low=1e6;for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let z=Number(A[i][j])/Number(S)-(i===j?.001:0);for(let k=0;k<j;k++)z-=L[i][k]*L[j][k];if(i===j){ck(z>0,"proposal");L[i][j]=Math.sqrt(z);low=Math.min(low,z)}else L[i][j]=z/L[j][j]}
let hi=Array.from({length:n},()=>new Float64Array(n)),lo=Array.from({length:n},()=>new Float64Array(n)),maxH=0,maxL=0;for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let z=Math.round(L[i][j]*Q),h=Math.floor(z/BB),l=z-h*BB;ck(Number.isSafeInteger(z),"safe coefficient");hi[i][j]=h;lo[i][j]=l;maxH=Math.max(maxH,Math.abs(h));maxL=Math.max(maxL,l)}
ck(n*maxH*maxH<2**52&&2*n*maxH*maxL<2**52&&n*maxL*maxL<2**52,"limbs");let d=Array(n).fill(0n),rad=Array(n).fill(0n);
for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let hh=0,hl=0,ll=0;for(let k=0;k<=j;k++){hh+=hi[i][k]*hi[j][k];hl+=hi[i][k]*lo[j][k]+lo[i][k]*hi[j][k];ll+=lo[i][k]*lo[j][k]}ck([hh,hl,ll].every(Number.isSafeInteger),"safe sum");let residual=A[i][j]*QQ-S*(BigInt(hh)*B*B+BigInt(hl)*B+BigInt(ll));if(i===j)d[i]=residual;else{rad[i]+=ab(residual);rad[j]+=ab(residual)}}
let mm=d.map((z,i)=>z-rad[i]),min=mm.reduce((a,b)=>a<b?a:b);ck(min>0n,"strict PSD");return{sh:r.sh,n,min:String(min),den:String(S*QQ),minFloor12:String(min*10n**12n/(S*QQ)),maxH,maxL,diag:d.map(String),radii:rad.map(String)}
}

function auditOdd(R,r,E,donor,Lnum,Lden,mixed){const B=2*R+1,N=B**3,S=10n**12n,T=mixed?1000n:1000000n;const fl=(n,d)=>n/d-(n<0n&&n%d?1n:0n),ce=(n,d)=>-fl(-n,d),abs=n=>n<0n?-n:n;
const k=fl(130773167904650n,r*r),a=fl((donor-r)*k,donor),b=fl(donor*Lnum*S,r*Lden),vl=fl(819303063920n,r),vu=ce(819303063925n,r),self=fl(-51120767329625n,r),D=K=>a*BigInt(K)+b-E;
function ck(x,m){if(!x)throw Error(m)}
const norm=v=>v[0]**2+v[1]**2+v[2]**2,add=(u,v)=>u.map((x,i)=>x+v[i]),sub=(u,v)=>u.map((x,i)=>x-v[i]),key=v=>v.join(','),pack=v=>String.fromCharCode(...v),dist=(u,v)=>norm(sub(u,v));
const orb=[],low=[];for(let s=0;s<2;s++)for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let z=-R;z<=R;z++){let p=[x,y,z],hi=Math.max(Math.abs(x),Math.abs(y),Math.abs(z))>1,id=orb.length;orb.push({s,p,hi,K:norm(p)});if(!hi)low.push(id)}
const enc=(p,s)=>s*N+(p[0]+R)*B*B+(p[1]+R)*B+p[2]+R;
const gcd=(a,b)=>{a=Math.abs(a);while(b)[a,b]=[b,a%b];return a},gcdB=(a,b)=>{a=abs(a);while(b)[a,b]=[b,a%b];return a},frac=(a,b)=>{let g=gcdB(a,b);return[a/g,b/g]},plus=(a,b)=>frac(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const pkey=(p,q)=>p*(2*N)+q,cache=new Map;
function pairs(p,q){let pk=pkey(p,q);if(cache.has(pk))return cache.get(pk);
 let P=orb[p],Q=orb[q],sum=add(P.p,Q.p),out=[],map=new Map;
 for(let u=P.s*N;u<(P.s+1)*N;u++){
 let t=sub(sum,orb[u].p);if(t.some(x=>Math.abs(x)>R))continue;let v=enc(t,Q.s);
 if(u>=v||u===p||u===q||v===p||v===q)continue;
 let d=dist(P.p,orb[u].p),num=1,den=d;ck(d>0,'zero pair');
 if(P.s===Q.s){let e=dist(P.p,orb[v].p);ck(e>0,'zero exchange');num=e-d;den=d*e;let g=gcd(num,den);num/=g;den/=g}
 if(!num)continue;
 let item={u,v,num,den,hi:orb[u].hi&&orb[v].hi,K:orb[u].K+orb[v].K};out.push(item);map.set(pkey(u,v),item)
 }let z={out,map};cache.set(pk,z);return z
}
function census(){
 const first=low.filter(x=>orb[x].s===0),byK=new Map();
 function dfs(i,p,K){if(p.length===7){if(K<=7){let a=byK.get(K)||[];a.push(p.slice());byK.set(K,a)}return}
  let rem=7-p.length;if(first.length-i<rem)return;let min=first.slice(i).map(x=>orb[x].K).sort((a,b)=>a-b).slice(0,rem).reduce((a,b)=>a+b,0);if(K+min>7)return;
  for(let j=i;j<=first.length-rem;j++){let x=first[j];if(K+orb[x].K>7)continue;p.push(x);dfs(j+1,p,K+orb[x].K);p.pop()}
 }dfs(0,[],0);
 ck(byK.size===2&&byK.get(6).length===1&&byK.get(7).length===72,'single shell');
 let sec=new Map();for(let K of [6,7])for(let x of byK.get(K))for(let y of byK.get(13-K)){let P=x.concat(y.map(z=>z+N)),m=key(P.reduce((v,z)=>add(v,orb[z].p),[0,0,0])),arr=sec.get(m)||[];arr.push(P);sec.set(m,arr)}
 let shape=m=>m.split(',').map(Number).map(Math.abs).sort((a,b)=>b-a).join(','),types={},maps=0,sets=new Map([...sec].map(([m,p])=>[m,new Set(p.map(pack))]));
 for(let [m,p] of sec){let sh=shape(m);if(!types[sh])types[sh]=[0,p.length];ck(types[sh][1]===p.length,'dim');types[sh][0]++}
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j)for(let sign=0;sign<8;sign++){let tr=p=>[i,j,3-i-j].map((z,l)=>((sign>>l)&1?-1:1)*p[z]);for(let [m,P] of sec){let dst=sets.get(key(tr(m.split(',').map(Number))));for(let p of P){let q=p.map(x=>enc(tr(orb[x].p),orb[x].s)).sort((a,b)=>a-b);ck(dst.has(pack(q)),'cubic');maps++}}}
 return {sec,types,maps}
}
function retained(old){let scores=new Map();for(let P of old){let occ=new Set(P);for(let i=0;i<14;i++)for(let j=i+1;j<14;j++){let p=P[i],q=P[j],sp=13-orb[p].K-orb[q].K;
 for(let rec of pairs(p,q).out){if(orb[rec.u].hi||orb[rec.v].hi||sp+rec.K!==15||occ.has(rec.u)||occ.has(rec.v))continue;
 let C=P.filter((_,k)=>k!==i&&k!==j).concat([rec.u,rec.v]).sort((a,b)=>a-b),ky=pack(C),z=scores.get(ky)||{C,s:[0n,1n]};z.s=plus(z.s,frac(BigInt(rec.num)**2n,BigInt(rec.den)**2n));scores.set(ky,z)
 }}}
 let ranked=[...scores.entries()].sort((a,b)=>{let x=b[1].s[0]*a[1].s[1]-a[1].s[0]*b[1].s[1];return x<0n?-1:x>0n?1:a[0]<b[0]?-1:1}),n=old.length*16;
 return {parents:old.concat(ranked.slice(0,n).map(x=>x[1].C)),avail:ranked.length,N:n,boundary:ranked.slice(n-1,n+1).map(x=>x[1].s.map(String))}
}
const tailcache=new Map;
function tail(Kp,d){let c=0;while(c*c<4*d)c++;let ky=Kp+':'+c;if(tailcache.has(ky))return tailcache.get(ky);let out=0n;
 for(let m=BigInt(R);m<=64n;m++){let K=BigInt(Kp)+2n*m*m-BigInt(c)*m;if(K<15n)K=15n;let den=D(K);ck(den>0n,'tail D');out+=ce(vu*vu*T*(24n*m*m+2n),m**4n*den)}
 ck(2n*D(BigInt(Kp)+2n*65n**2n-BigInt(c)*65n)>=a*65n**2n,'tail guard');ck(6*65-2*c>0,'tail monotone');out+=ce(vu*vu*T*52n,3n*a*64n**3n);tailcache.set(ky,out);return out
}
const kernelcache=new Map;
function highkernel(A,B){let akey=pkey(A.p,A.q),bkey=pkey(B.p,B.q),ky=A.sp+':'+Math.min(akey,bkey)+':'+Math.max(akey,bkey);if(kernelcache.has(ky))return kernelcache.get(ky);
 ck(A.sp===B.sp&&orb[A.p].s===orb[B.p].s&&orb[A.q].s===orb[B.q].s&&key(add(orb[A.p].p,orb[A.q].p))===key(add(orb[B.p].p,orb[B.q].p)),'compatible');
 let n=0,lo=0n,hi=0n,x=pairs(A.p,A.q),y=pairs(B.p,B.q);
 for(let c of x.out){if(!c.hi)continue;let v=y.map.get(pkey(c.u,c.v));if(!v)continue;let K=A.sp+c.K;ck(K>=15&&K%2===1&&D(K)>0,'high K');let nm=vu*vu*T*BigInt(c.num*v.num),dn=D(K)*BigInt(c.den*v.den);lo+=fl(nm,dn);hi+=ce(nm,dn);n++}
 let z={n,lo,hi};kernelcache.set(ky,z);return z
}
function calculate(Ps,sh){let n=Ps.length,pi=new Map(Ps.map((p,i)=>[pack(p),i])),groups=new Map,children=new Map,H=Array.from({length:n},()=>Array(n).fill(null)),GL=Array.from({length:n},()=>Array(n).fill(0n)),GU=Array.from({length:n},()=>Array(n).fill(0n)),diags=[],tails=Array(n).fill(0n),lowLinks=0,highLinks=0,inside=0,groupPairs=0;
 for(let i=0;i<n;i++){let P=Ps[i],occ=new Set(P),Kp=P.reduce((a,x)=>a+orb[x].K,0),diag=BigInt(Kp)*k*T+self*T;
 ck(Kp===13||Kp===15,'P K');ck(key(P.reduce((v,x)=>add(v,orb[x].p),[0,0,0]))===sh,'P mom');
 for(let j=0;j<14;j++)for(let l=j+1;l<14;l++){let p=P[j],q=P[l],sp=Kp-orb[p].K-orb[q].K,sg=(j+l-1)%2?-1:1,ss=P.filter((_,r)=>r!==j&&r!==l),gk=pack(ss),group=groups.get(gk)||[];group.push({i,p,q,sp,sg,Kp});groups.set(gk,group);
 let dst=dist(orb[p].p,orb[q].p);if(orb[p].s===orb[q].s)diag-=ce(vu*T,BigInt(dst));
 for(let rec of pairs(p,q).out){if(rec.hi||occ.has(rec.u)||occ.has(rec.v))continue;
 let child=ss.slice(),sg2=sg;for(let o of [rec.v,rec.u]){let at=child.findIndex(x=>x>o);if(at<0)at=child.length;if(at%2)sg2=-sg2;child.splice(at,0,o)}
 let ky=pack(child),ji=pi.get(ky),num=sg2*rec.num;
 if(ji!==undefined){ck(!H[i][ji],'duplicate H');H[i][ji]=[num,rec.den];inside++;continue}
 let K=sp+rec.K;ck(K>=15&&K%2===1,'Q low');let z=children.get(ky)||{K,V:[]};ck(z.K===K&&!z.V.some(x=>x[0]===i),'duplicate child');z.V.push([i,num,rec.den]);children.set(ky,z);lowLinks++;
 }}diags.push(diag)}
 function Gram(i,j,lo,hi){GL[i][j]+=lo;GU[i][j]+=hi}
 for(let group of groups.values()){
 for(let x of group)tails[x.i]+=BigInt(group.length)*tail(x.Kp,dist(orb[x.p].p,orb[x.q].p));
 for(let i=0;i<group.length;i++)for(let j=i;j<group.length;j++){let x=group[i],y=group[j],z=highkernel(x,y),sg=x.sg*y.sg,lo=sg>0?z.lo:-z.hi,hi=sg>0?z.hi:-z.lo;Gram(x.i,y.i,lo,hi);if(i!==j)Gram(y.i,x.i,lo,hi);else highLinks+=z.n;groupPairs++}
 }
 for(let {K,V} of children.values())for(let [i,x,xd] of V)for(let [j,y,yd] of V){let nm=vu*vu*T*BigInt(x*y),dn=D(K)*BigInt(xd*yd);Gram(i,j,fl(nm,dn),ce(nm,dn))}
 let M=Array.from({length:n},()=>Array(n).fill(0n)),minD=null,minG=null;
 for(let i=0;i<n;i++){let d=diags[i]-E*T-GU[i][i]-tails[i],rad=0n,g=d;if(minD===null||d<minD)minD=d;
 for(let j=0;j<n;j++)if(i!==j){let [x,y]=H[i][j]||[0,1],[u,v]=H[j][i]||[0,1];ck(x*v===u*y&&GL[i][j]===GL[j][i]&&GU[i][j]===GU[j][i],'Hermitian');
 let lo=fl(BigInt(x)*(x<0?vu:vl)*T,BigInt(y))-GU[i][j],hi=ce(BigInt(x)*(x<0?vl:vu)*T,BigInt(y))-GL[i][j],mid=fl(lo+hi,2n);M[i][j]=mid;rad+=abs(lo-mid)>abs(hi-mid)?abs(lo-mid):abs(hi-mid);g-=abs(lo)>abs(hi)?abs(lo):abs(hi)}
 M[i][i]=d-rad;if(minG===null||g<minG)minG=g}
 // Symmetric upper-triangle fraction-free LDL elimination, distinct full matrix replay.
 let W=M.map(x=>x.slice()),last=1n,piv=[],neg=0;for(let i=0;i<n;i++){let p=W[i][i];ck(p!==0n,'zero leading pivot');if(p*last<0n)neg++;piv.push(String(p));for(let j=i+1;j<n;j++)for(let l=j;l<n;l++){let t=W[j][l]*p-W[i][j]*W[i][l];ck(t%last===0n,'division');W[j][l]=t/last}last=p}
 return {sh,n,neg,lowChildren:children.size,lowLinks,highLinks,inside,groups:groups.size,groupPairs,maxGroup:Math.max(...[...groups.values()].map(x=>x.length)),maxTail:String(tails.reduce((a,b)=>a>b?a:b,0n)),minDiag:String(minD),minGersh:String(minG),matrix:M.map(x=>x.map(String)),piv}
}

let c0=census(),out=[];for(let sh of ['2,1,0','1,1,1','1,0,0']){let P=c0.sec.get(sh),sel=mixed?retained(P):{parents:P};let p=calculate(sel.parents,sh);out.push({...p,selection:mixed?{avail:sel.avail,N:sel.N,boundary:sel.boundary}:null})}return out
}

function scalars(){
const S=10n**65n,D=10n**12n,F=(a,b)=>a/b-(a<0n&&a%b?1n:0n),C=(a,b)=>-F(-a,b);
function atan(n){let l=0n,u=0n;for(let i=0;i<120;i++){let d=BigInt(2*i+1)*BigInt(n)**BigInt(2*i+1);if(i%2){l-=C(S,d);u-=F(S,d)}else{l+=F(S,d);u+=C(S,d)}}return[l,u+C(S,241n*BigInt(n)**241n)]}
let x=atan(2),y=atan(3),pl=4n*(x[0]+y[0]),pu=4n*(x[1]+y[1]);function root(n){let a=0n,b=10n*S;while(b-a>1n){let m=(a+b)/2n;if(m*m*m<=n)a=m;else b=m}return[a,b]}
let Llo=root(F(56n*pl*S*S,3n))[0],Lhi=root(C(56n*pu*S*S,3n))[1],kL=F(2n*pl*pl*D,Lhi*Lhi),kU=C(2n*pu*pu*D,Llo*Llo),vL=F(S*S*D,pu*Lhi),vU=C(S*S*D,pl*Llo),self=F(-2837297480n*7n*S*D,1000000000n*Llo);
let k=F(130773167904650n,100n),vl=F(819303063920n,10n),vu=C(819303063925n,10n),sel=F(-51120767329625n,10n);if(k>kL||vl>vL||vu<vU||sel>self)throw Error('constants');
let a2=F(k,2n),b2=-1608012000000n,a3=F(2n*k,3n),b3=-4768806000000n,N=1043177817425054333457294n,K=12643977891931902500362596n,T6=F(3632587997352n*K,N),U6=31042483647566n,U=C(15n*U6-6n*T6,25n),E=8063464342292n,U09=C(6n*U6-2n*T6,9n),E09=10915705907407n,chordNum=81n*E09-40n*804006000000n,chordDen=110n;
if(E-U!==5000000000n||E09-U09!==5000000000n||a2*16n+b2<E||a3*15n+b3<E)throw Error('scalar guard');return Object.fromEntries(Object.entries({kL,kU,vL,vU,self,k,vl,vu,sel,a2,b2,a3,b3,T6,U,E,U09,E09,Q16:16n*a2+b2,Q15:15n*a3+b3,spin2gap:E-U,spin3gap:15n*a3+b3-U,oddChordNum:chordNum,oddChordDen:chordDen,oddChordFloor12:F(chordNum,chordDen)}).map(([k,v])=>[k,String(v)]))
}

function d14HF(sec,r,E,R,requested){
const B=2*R+1,N=B**3,S=10n**12n,P=1000000n,F=(a,b)=>a/b-(a<0n&&a%b?1n:0n),C=(a,b)=>a/b+(a>0n&&a%b?1n:0n),abs=x=>x<0n?-x:x,k=F(130773167904650n,r*r),vl=F(819303063920n,r),vu=C(819303063925n,r),self=F(-51120767329625n,r),a=F((20n-r)*k,20n),b=F(-402003n*20n*S,500000n*r),dK=K=>a*BigInt(K)+b-E;
const norm=v=>v.reduce((t,x)=>t+x*x,0),sub=(a,b)=>a.map((x,i)=>x-b[i]),add=(a,b)=>a.map((x,i)=>x+b[i]),pk=v=>v.join(",");
let coords=[],spin=[],nn=[],low=[];for(let s=0;s<2;s++)for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let z=-R;z<=R;z++){coords.push([x,y,z]);spin.push(s);nn.push(x*x+y*y+z*z);low.push(Math.max(Math.abs(x),Math.abs(y),Math.abs(z))<=1)}
const enc=(p,s)=>s*N+(p[0]+R)*B*B+(p[1]+R)*B+p[2]+R,key=p=>String.fromCharCode(...p),lowIds=[[],[]];for(let q=0;q<coords.length;q++)if(low[q])lowIds[spin[q]].push(q);
let hhCache=new Map,hhOut=new Map,call=0,cacheHits=0;
function coef(p,q,u,w){let d1=norm(sub(coords[u],coords[p]));if(!d1)throw Error("zero d");if(spin[p]!==spin[q])return[1,d1];let d2=norm(sub(coords[u],coords[q]));if(!d2)throw Error("zero ex");return[d2-d1,d1*d2]}
function highOutputs(p,q){let ky=String.fromCharCode(p,q),v=hhOut.get(ky);if(v)return v;let s=add(coords[p],coords[q]),outs=[];for(let u=spin[p]*N;u<(spin[p]+1)*N;u++){if(low[u])continue;let w=sub(s,coords[u]);if(w.some(x=>Math.abs(x)>R))continue;let v=enc(w,spin[q]);if(low[v]||u>=v)continue;let [n,d]=coef(p,q,u,v);if(!n)continue;let K=nn[u]+nn[v];outs.push([u,v,K,n,d])}hhOut.set(ky,outs);return outs}
function kernel(p,q,u,w,sp){let l=String.fromCharCode(p,q),m=String.fromCharCode(u,w),ky=sp+':'+(l<m?l+m:m+l);if(hhCache.has(ky)){cacheHits++;return hhCache.get(ky)}call++;
 if(spin[p]!==spin[u]||spin[q]!==spin[w]||pk(add(coords[p],coords[q]))!==pk(add(coords[u],coords[w])))throw Error("incompatible spectator group");
 let lo=0n,hi=0n,count=0;
 for(let [c,e,K0,n,d] of highOutputs(p,q)){let K=sp+K0;if(K<16||K%2)throw Error('high K');let [v,x]=coef(u,w,c,e);if(!v)continue;let num=vu*vu*BigInt(n)*BigInt(v)*P,den=dK(K)*BigInt(d)*BigInt(x);if(den<=0n)throw Error("Q");lo+=F(num,den);hi+=C(num,den);count++}
 let ret={lo,hi,count};hhCache.set(ky,ret);return ret}
function tailPerPair(cc,Kp=14){let sum=0n;for(let m=BigInt(R);m<=64n;m++){let K=BigInt(Kp)+2n*m*m-BigInt(cc)*m;if(K<16n)K=16n;let den=dK(K);if(den<=0n)throw Error("tail guard");sum+=C(vu*vu*BigInt(24n*m*m+2n)*P,m**4n*den)}if(2n*dK(BigInt(Kp)+2n*65n**2n-BigInt(cc)*65n)<a*65n**2n)throw Error("tail integration");return sum+C(vu*vu*52n*P,3n*a*64n**3n)}const tp=tailPerPair(6),tcache=new Map();function refined(u,v,Kp){let d=norm(sub(coords[u],coords[v])),cc=0;while(cc*cc<4*d)cc++;let ky=Kp+':'+cc;if(!tcache.has(ky))tcache.set(ky,tailPerPair(cc,Kp));return tcache.get(ky)}
function run(sh){const ds=sec.get(sh),parents=ds.map(o=>o.flatMap((v,s)=>v.map(p=>enc(p,s))).sort((a,b)=>a-b)),n=parents.length,pMap=new Map(parents.map((p,i)=>[key(p),i])),groups=new Map,weights=Array(n).fill(0),wTail=Array(n).fill(0n),children=new Map,diag=[],H=Array.from({length:n},()=>Array(n).fill(null)),GL=Array.from({length:n},()=>Array(n).fill(0n)),GU=Array.from({length:n},()=>Array(n).fill(0n));let links=0,inside=0,excludedHF=0,highLinks=0,groupPairs=0,K16=0;
for(let i=0;i<n;i++){
 let p=parents[i],occ=new Set(p),Kp=p.reduce((s,i)=>s+nn[i],0),di=BigInt(Kp)*k*P+self*P;
 if((Kp!==14&&Kp!==12)||pk(p.reduce((s,i)=>add(s,coords[i]),[0,0,0]))!==sh)throw Error("bad parent");
 for(let j=0;j<14;j++)for(let l=j+1;l<14;l++){
  let u=p[j],v=p[l],s0=((j+l-1)%2?-1:1),spect=p.filter((_,x)=>x!==j&&x!==l),gkey=key(spect),group=groups.get(gkey);if(!group){group=[];groups.set(gkey,group)}group.push({i,u,v,s0,Kp,sp:Kp-nn[u]-nn[v]});
  if(spin[u]===spin[v])di-=C(vu*P,BigInt(norm(sub(coords[u],coords[v]))));
  let sum=add(coords[u],coords[v]),cand=new Set(lowIds[spin[u]]);
  for(let e of lowIds[spin[v]]){let q=sub(sum,coords[e]);if(q.some(x=>Math.abs(x)>R))continue;cand.add(enc(q,spin[u]))}
  for(let c of cand){if(occ.has(c))continue;let w=sub(sum,coords[c]);if(w.some(x=>Math.abs(x)>R))continue;let e=enc(w,spin[v]);if(c>=e||occ.has(e))continue;if(!low[c]&&!low[e])throw Error("partition");let [num,den]=coef(u,v,c,e);if(!num)continue;let ch=spect.slice(),sg=s0;for(let x of [e,c]){let t=ch.findIndex(y=>y>x);if(t<0)t=ch.length;if(t%2)sg=-sg;ch.splice(t,0,x)}num*=sg;let code=key(ch),ji=pMap.get(code);
  if(ji!==undefined){if(H[i][ji]!==null)throw Error("duplicate internal");H[i][ji]=[num,den];inside++;continue}
  let K=Kp-nn[u]-nn[v]+nn[c]+nn[e];if(K===12){if(sh!=="0,0,0")throw Error("HF mismatch");excludedHF++;continue}
  if(K<16||K%2)throw Error("Q K");let z=children.get(code);if(!z){z={K,vs:[]};children.set(code,z)}if(z.K!==K||z.vs.some(t=>t[0]===i))throw Error("child duplicate");z.vs.push([i,num,den]);links++;if(K===16)K16++;
  }
 }diag.push(di)
}
for(let group of groups.values()){
 for(let e of group){weights[e.i]+=group.length;wTail[e.i]+=BigInt(group.length)*refined(e.u,e.v,e.Kp)}
 for(let j=0;j<group.length;j++){let x=group[j];for(let l=j;l<group.length;l++){let y=group[l],w=kernel(x.u,x.v,y.u,y.v,x.sp),sg=x.s0*y.s0,lo=sg>0?w.lo:-w.hi,hi=sg>0?w.hi:-w.lo;GL[x.i][y.i]+=lo;GU[x.i][y.i]+=hi;if(j!==l){GL[y.i][x.i]+=lo;GU[y.i][x.i]+=hi}groupPairs++;if(j===l)highLinks+=w.count}}
}
for(let z of children.values()){let d=dK(z.K);for(let [i,x,m] of z.vs)for(let [j,y,n0] of z.vs){let num=vu*vu*BigInt(x)*BigInt(y)*P,q=d*BigInt(m)*BigInt(n0);GL[i][j]+=F(num,q);GU[i][j]+=C(num,q)}}
let margin=[],diagLo=[],matrix=Array.from({length:n},()=>Array(n).fill(0n));for(let i=0;i<n;i++){let d=diag[i]-E*P-GU[i][i]-wTail[i];diagLo.push(d);let sum=d,rad=0n;for(let j=0;j<n;j++){if(i===j)continue;let [u,v]=H[i][j]||[0,1],[x,y]=H[j][i]||[0,1];if(u*y!==x*v||GL[i][j]!==GL[j][i]||GU[i][j]!==GU[j][i])throw Error("Hermitian");let lo=F(BigInt(u)*(u<0?vu:vl)*P,BigInt(v))-GU[i][j],hi=C(BigInt(u)*(u<0?vl:vu)*P,BigInt(v))-GL[i][j];sum-=abs(lo)>abs(hi)?abs(lo):abs(hi);let m=F(lo+hi,2n);rad+=abs(lo-m)>abs(hi-m)?abs(lo-m):abs(hi-m);matrix[i][j]=m;}margin.push(sum);matrix[i][i]=d-rad}
let min=margin.reduce((x,y)=>x<y?x:y),mnD=diagLo.reduce((x,y)=>x<y?x:y);return {sh,n,children:children.size,links,inside,excludedHF,K16,groups:groups.size,groupPairs,highLinks,maxWeight:Math.max(...weights),maxGroup:Math.max(...[...groups.values()].map(x=>x.length)),cache:hhCache.size,cacheHits,tailPerPair:String(tp),minDiag:String(mnD),minGersh:String(min),badRows:margin.filter(x=>x<=0n).length,maxTail:String(wTail.reduce((a,b)=>a>b?a:b)),matrix:matrix.map(r=>r.map(String)),margins:margin.map(String)}
}
return requested.map(sh=>{let out=run(sh);return out})
}
// Replay main: d14compute(shellCensus().byTotal[14],10n,8063464342292n,4,['0,0,0','1,1,0']).map(r=>({congruence:congruence(r),gram:gramPSD(r)})); scalars();
// Odd controls: auditOdd(R,r,E,donor,Lnum,Lden,mixed), inputs from audit note. .95 scale factor 2: multiply k numerator4 and v/self numerators2 before running at r19, donor60.
// Appended HF: let z=shellCensus();z.byTotal[14].get('0,0,0').unshift([z.byK.get(6)[0],z.byK.get(6)[0]]); for(const E of [7400000000000n,7500000000000n,7740000000000n]) congruence(d14HF(z.byTotal[14],10n,E,4,['0,0,0'])[0]);
