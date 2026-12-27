function constants(){
const S=10n**70n,F=(a,b)=>a/b-(a<0n&&a%b?1n:0n),C=(a,b)=>-F(-a,b);
function atan(n){let l=0n,u=0n;for(let i=0;i<100;i++){let d=(2n*BigInt(i)+1n)*BigInt(n)**BigInt(2*i+1),a=F(S,d),b=C(S,d);if(i%2){l-=b;u-=a}else{l+=a;u+=b}}// even term count yields underestimate; next positive term upper
 return [l,u+C(S,201n*BigInt(n)**201n)]}
let [a,b]=atan(5),[c,d]=atan(239),piL=16n*a-4n*d,piU=16n*b-4n*c;
function cb(x){let l=0n,u=10n*S;while(l+1n<u){let m=(l+u)/2n;if(m*m*m<=x)l=m;else u=m}return [l,u]}
let Llo=cb(F(56n*piL*S*S,3n))[0],Lhi=cb(C(56n*piU*S*S,3n))[1],D=10n**12n;
let kL=F(200n*piL*piL*D,Lhi*Lhi),kU=C(200n*piU*piU*D,Llo*Llo),
vL=F(10n*S*S*D,piU*Lhi),vU=C(10n*S*S*D,piL*Llo),selfL=F(-2837297480n*70n*S*D,1000000000n*Llo);
return {k:[String(kL),String(kU)],v:[String(vL),String(vU)],selfL:String(selfL)}
}

function shellCensus(){
const v=[],norm=x=>x.reduce((s,y)=>s+y*y,0);for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++)for(let z=-1;z<=1;z++)v.push([x,y,z]);
let byK=new Map;function comb(start,list,K){if(list.length===7){if(K>=6&&K<=8){let z=byK.get(K)||[];z.push(list.map(i=>v[i]));byK.set(K,z)}return}for(let i=start;i<=v.length-7+list.length;i++){let t=K+norm(v[i]);if(t<=8)comb(i+1,[...list,i],t)}}comb(0,[],0);
const mom=(a,b)=>[0,1,2].map(i=>a.reduce((s,p)=>s+p[i],0)+b.reduce((s,p)=>s+p[i],0)).join(',');
let byTotal={};for(let K=13;K<=14;K++){let map=new Map;for(let [j,A] of byK){let B=byK.get(K-j);if(!B)continue;for(let a of A)for(let b of B){let m=mom(a,b),d=map.get(m)||[];d.push([a,b]);map.set(m,d)}}byTotal[K]=map}
return {byK,byTotal}}
function verifyCubic(map){
const id=p=>p.map(q=>q.map(v=>v.join(',')).sort().join(';')).join('|'),absType=x=>x.split(',').map(Number).map(Math.abs).sort((a,b)=>b-a).join(',');
let sets=new Map([...map].map(([m,states])=>[m,new Set(states.map(id))])),types={};
for(let [m,states] of sets){let t=absType(m);if(!types[t])types[t]=[0,states.size];if(types[t][1]!==states.size)throw Error('sector type dim');types[t][0]++}
let maps=0;for(let x=0;x<3;x++)for(let y=0;y<3;y++)if(x!==y){let z=3-x-y;for(let sign=0;sign<8;sign++){let f=v=>[x,y,z].map((i,j)=>((sign>>j)&1?-1:1)*v[i]);for(let [m,states] of map){let t=sets.get(f(m.split(',').map(Number)).join(','));for(let ds of states){if(!t?.has(id(ds.map(sp=>sp.map(f)))))throw Error('cubic');maps++}}}}
return {types,maps,count:[...sets.values()].reduce((s,t)=>s+t.size,0),sectors:map.size}}
function directSchur(sectors,R=4,r=9n,E=10915705907407n,donor=20n,Lnum=-402003n,Lden=500000n,Kparent=14,reps=null,mixed=false,refined=false){
const B=2*R+1,N=B**3,F=(n,d)=>n/d-(n<0n&&n%d?1n:0n),C=(n,d)=>-F(-n,d),abs=n=>n<0n?-n:n,Sn=10n**12n,T=mixed?1000n:10n**6n,S=Sn*T,k=F(130773167904650n,r*r),vl=F(819303063920n,r),vu=C(819303063925n,r),self=F(-51120767329625n,r),a=F((donor-r)*k,donor),b=F(donor*Lnum*Sn,r*Lden),dK=K=>a*BigInt(K)+b-E;
const norm=x=>x.reduce((s,y)=>s+y*y,0),sum=(x,y)=>x.map((v,i)=>v+y[i]),sub=(x,y)=>x.map((v,i)=>v-y[i]),pk=x=>x.join(',');
const orbs=[];for(let s=0;s<2;s++)for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let z=-R;z<=R;z++){let p=[x,y,z];orbs.push({s,p,K:norm(p),hi:Math.max(...p.map(Math.abs))>1, id:orbs.length})}
const decode=(v,s)=>s*N+(v[0]+R)*B*B+(v[1]+R)*B+v[2]+R;
const gcd=(x,y)=>{x=Math.abs(x);y=Math.abs(y);while(y){let t=x%y;x=y;y=t}return x},pack=v=>String.fromCharCode(...v);
let Pcache=new Map,Kcache=new Map;
function outputs(p,q){
 let idx=p*orbs.length+q;if(Pcache.has(idx))return Pcache.get(idx);let p0=orbs[p],q0=orbs[q],total=sum(p0.p,q0.p),map=new Map;
 for(let u=p0.s*N;u<(p0.s+1)*N;u++){
   let v0=sub(total,orbs[u].p);if(v0.some(x=>Math.abs(x)>R))continue;let v=decode(v0,q0.s);if(u===v||u===p||u===q||v===p||v===q)continue;
   let d=norm(sub(orbs[u].p,p0.p));if(!d)throw Error('zero direct');
   let i=Math.min(u,v),j=Math.max(u,v),sg=u<v?1:-1,ky=i*orbs.length+j,rec=map.get(ky);
   if(!rec){rec={i,j,num:0,den:1,hi:orbs[i].hi&&orbs[j].hi};map.set(ky,rec)}
   let n=rec.num*d+sg*rec.den,D=rec.den*d,g=gcd(n,D);rec.num=n/g;rec.den=D/g;
 }
 for(let [key,x] of map)if(!x.num)map.delete(key);
 Pcache.set(idx,map);return map
}
function kernel(u,v,p,q,sp){
 let x=u*orbs.length+v,y=p*orbs.length+q,ky=sp+':'+Math.min(x,y)+':'+Math.max(x,y);if(Kcache.has(ky))return Kcache.get(ky);
 if(orbs[u].s!==orbs[p].s||orbs[v].s!==orbs[q].s||pk(sum(orbs[u].p,orbs[v].p))!==pk(sum(orbs[p].p,orbs[q].p)))throw Error('incompatible');
 let lo=0n,hi=0n,count=0;let A=outputs(u,v),B=outputs(p,q);
 for(let [key,x] of A){if(!x.hi)continue;let y=B.get(key);if(!y)continue;let K=sp+orbs[x.i].K+orbs[x.j].K,D=dK(K)*BigInt(x.den*y.den);if(K<Kparent+2||D<=0n||K%2!==Kparent%2)throw Error('Q high');let N=vu*vu*T*BigInt(x.num*y.num);lo+=F(N,D);hi+=C(N,D);count++}
 let v0={lo,hi,count};Kcache.set(ky,v0);return v0
}
function getTail(Kp,cc){let out=0n;for(let m=BigInt(R);m<=64n;m++){let K=BigInt(Kp)+2n*m*m-BigInt(cc)*m;if(K<BigInt(Kparent+2))K=BigInt(Kparent+2);let D=dK(K);if(D<=0n)throw Error('tail');out+=C(vu*vu*(24n*m*m+2n)*T,m**4n*D)}if(2n*dK(BigInt(Kp)+2n*65n*65n-BigInt(cc)*65n)<a*65n*65n)throw Error('tailguard');return out+C(vu*vu*52n*T,3n*a*64n**3n)}
let tail=getTail(Kparent,mixed&&!refined?7:6),tc=new Map;function pt(k,dist){let c=0;while(c*c<4*dist)c++;let p=k+':'+c;if(!tc.has(p))tc.set(p,getTail(k,c));return tc.get(p)}
if(!reps)reps=[...sectors.keys()].filter(m=>m===m.split(',').map(Number).map(Math.abs).sort((a,b)=>b-a).join(','));
let results=[];
for(let sh of reps){
 let parents=sectors.get(sh).map(ds=>ds.flatMap((v,s)=>v.map(p=>decode(p,s))).sort((a,b)=>b-a)),n=parents.length,pi=new Map(parents.map((P,i)=>[pack(P),i])),groups=new Map,children=new Map,H=Array.from({length:n},()=>Array(n).fill(null)),GL=Array.from({length:n},()=>Array(n).fill(0n)),GU=Array.from({length:n},()=>Array(n).fill(0n)),diag=[],KK=[],exchange=[],weights=Array(n).fill(0),wTail=Array(n).fill(0n),inside=0,excludedHF=0,lowLinks=0,highLinks=0,Knext=0,maxDist=0,groupPairs=0;
 for(let i=0;i<n;i++){
  let P=parents[i],occ=new Set(P),Kp=P.reduce((a,p)=>a+orbs[p].K,0),d=BigInt(Kp)*k*T+self*T,ex=0n;
  if((Kp!==Kparent&&(!mixed||Kp!==15))||pk(P.reduce((a,p)=>sum(a,orbs[p].p),[0,0,0]))!==sh)throw Error('rank');
  for(let j=0;j<14;j++)for(let l=j+1;l<14;l++){
    let u=P[l],v=P[j],ss=P.filter((_,k)=>k!==j&&k!==l),sg=((l+j)%2===0?-1:1)*-1; // descending p then q removal: p index l; q index j; product (-1)^(l+j). 
    // sign for descending representation with canonical c<e insertion via e then c: actual remove parity = (-1)^(l+j); store explicit.
    sg=((l+j)%2===0?1:-1);
    let g=pack(ss),G=groups.get(g)||[];G.push({i,u,v,sg,Kp,sp:Kp-orbs[u].K-orbs[v].K});groups.set(g,G);
    let dst=norm(sub(orbs[u].p,orbs[v].p));maxDist=Math.max(maxDist,dst);
    if(orbs[u].s===orbs[v].s){d-=C(vu*T,BigInt(dst));if(27720n%BigInt(dst))throw Error('LCM');ex-=27720n/BigInt(dst)}
    for(const rec of outputs(u,v).values()){
      if(rec.hi)continue;let {i:c,j:e,num,den}=rec;if(occ.has(c)||occ.has(e))continue;
      let child=ss.slice(),s1=sg;for(let x of [e,c]){let at=child.findIndex(y=>y<x);if(at<0)at=child.length;if(at%2)s1=-s1;child.splice(at,0,x)}
      num*=s1;let key=pack(child),ji=pi.get(key);
      if(ji!==undefined){if(H[i][ji])throw Error('duplicate H');H[i][ji]=[num,den];inside++;continue}
      let K=Kp-orbs[u].K-orbs[v].K+orbs[c].K+orbs[e].K;
      if(K===12){if(sh!=='0,0,0'||Kparent!==14)throw Error('unexpected HF');excludedHF++;continue}
      if(K<Kparent+2||K%2!==Kparent%2)throw Error('Q low');
      let ent=children.get(key)||{K,V:[]};if(ent.K!==K||ent.V.some(x=>x[0]===i))throw Error('duplicate finite');ent.V.push([i,num,den]);children.set(key,ent);lowLinks++;if(K===Kparent+2)Knext++;
    }
  }diag.push(d);exchange.push(ex);KK.push(Kp)
 }
 for(let group of groups.values()){
  for(let x of group){weights[x.i]+=group.length;wTail[x.i]+=BigInt(group.length)*(refined?pt(x.Kp,norm(sub(orbs[x.u].p,orbs[x.v].p))):tail)}
  for(let z=0;z<group.length;z++)for(let w=z;w<group.length;w++){let A=group[z],B=group[w],v=kernel(A.u,A.v,B.u,B.v,A.sp),sg=A.sg*B.sg,lo=sg===1?v.lo:-v.hi,hi=sg===1?v.hi:-v.lo;GL[A.i][B.i]+=lo;GU[A.i][B.i]+=hi;if(z!==w){GL[B.i][A.i]+=lo;GU[B.i][A.i]+=hi}else highLinks+=v.count;groupPairs++}
 }
 for(let {K,V} of children.values())for(let [i,b,bd] of V)for(let [j,c,cd] of V){let N=vu*vu*T*BigInt(b*c),D=dK(K)*BigInt(bd*cd);GL[i][j]+=F(N,D);GU[i][j]+=C(N,D)}
 let minG=null,minD=null,badRows=0,matrix=Array.from({length:n},()=>Array(n).fill(0n));
 for(let i=0;i<n;i++){let d=diag[i]-E*T-GU[i][i]-wTail[i],g=d,rad=0n;if(minD===null||d<minD)minD=d;for(let j=0;j<n;j++){if(i===j)continue;let [x,y]=H[i][j]||[0,1],[z,w]=H[j][i]||[0,1];if(x*w!==z*y||GL[i][j]!==GL[j][i]||GU[i][j]!==GU[j][i])throw Error('Hermitian');let l=F(BigInt(x)*(x<0?vu:vl)*T,BigInt(y))-GU[i][j],u=C(BigInt(x)*(x<0?vl:vu)*T,BigInt(y))-GL[i][j];g-=abs(l)>abs(u)?abs(l):abs(u);let m=F(l+u,2n);matrix[i][j]=m;rad+=abs(l-m)>abs(u-m)?abs(l-m):abs(u-m)}matrix[i][i]=d-rad;if(g<=0n)badRows++;if(minG===null||g<minG)minG=g}
 let negatives=[],negative2=0,minor=null;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let d=matrix[i][i]*matrix[j][j]-matrix[i][j]*matrix[i][j];if(d<0n){negative2++;negatives.push({i,j,d:String(d),diag:[String(matrix[i][i]),String(matrix[j][j])],off:String(matrix[i][j])});if(!minor||d<BigInt(minor.d))minor={i,j,d:String(d),diag:[String(matrix[i][i]),String(matrix[j][j])],off:String(matrix[i][j])}}}
 let M=matrix.map(r=>Float64Array.from(r,x=>Number(x)/Number(S))),L=Array.from({length:n},()=>new Float64Array(n)),perm=Array.from({length:n},(_,i)=>i),piv=[],psd=true,neg=0;
for(let i=0;i<n;i++){let j=i;for(let k=i+1;k<n;k++)if(Math.abs(M[k][k])>Math.abs(M[j][j]))j=k;if(i!==j){[M[i],M[j]]=[M[j],M[i]];[L[i],L[j]]=[L[j],L[i]];[perm[i],perm[j]]=[perm[j],perm[i]];for(let k=0;k<n;k++){let t=M[k][i];M[k][i]=M[k][j];M[k][j]=t}}let d=M[i][i];if(!Number.isFinite(d)||d===0){psd=false;break}piv.push(d);if(d<0){neg++;psd=false}L[i][i]=1;for(let j=i+1;j<n;j++)L[j][i]=M[j][i]/d;for(let j=i+1;j<n;j++)for(let k=j;k<n;k++){M[k][j]-=L[j][i]*L[k][i]*d;M[j][k]=M[k][j]}}
let exact=null;if(piv.length===n){const Q=2n**40n,sc=Number(Q),B0=Array.from({length:n},()=>new Float64Array(n)),B=Array.from({length:n},()=>Array(n).fill(0n));for(let i=0;i<n;i++){B0[i][i]=1;B[i][i]=Q;for(let j=0;j<i;j++){let z=0;for(let k=j;k<i;k++)z+=L[i][k]*B0[k][j];B0[i][j]=-z;let q=Math.round(-z*sc);if(!Number.isSafeInteger(q))throw Error('overflow');B[i][j]=BigInt(q)}}let AP=perm.map(i=>perm.map(j=>matrix[i][j])),BA=Array.from({length:n},()=>Array(n).fill(0n));for(let i=0;i<n;i++)for(let j=0;j<n;j++){let z=0n;for(let k=0;k<=i;k++)z+=B[i][k]*AP[k][j];BA[i][j]=z}
let dd=Array(n).fill(0n),rr=Array(n).fill(0n);for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let z=0n;for(let k=0;k<=j;k++)z+=BA[i][k]*B[j][k];if(i===j)dd[i]=z;else{rr[i]+=abs(z);rr[j]+=abs(z)}}let mm=dd.map((x,i)=>abs(x)-rr[i]),min=mm.reduce((a,b)=>a<b?a:b),nneg=dd.filter(x=>x<0n).length;exact={pass:min>0n,neg:nneg,min:String(min),den:String(S*Q*Q),diag:dd.map(String),radii:rr.map(String),perm};psd=exact.pass&&nneg===0}
results.push({KK,a:String(a),b:String(b),k:String(k),self:String(self),Cmat:exchange.map((e,i)=>H[i].map((h,j)=>i===j?String(e):h?String(BigInt(h[0])*27720n/BigInt(h[1])):'0')),GL:GL.map(r=>r.map(String)),GU:GU.map(r=>r.map(String)),wTail:wTail.map(String),c:String(E-(BigInt(Kparent)*a+b)),scalar:String(BigInt(Kparent)*(k-a)+self-b),vl:String(vl),vu:String(vu),scale:String(S),psd,piv,neg,exact,matrix:matrix.map(r=>r.map(String)),negative2,minor,negatives,maxTail:String(wTail.reduce((x,y)=>x>y?x:y,0n)),sh,n,lowChildren:children.size,lowLinks,highLinks,inside,excludedHF,Knext,groups:groups.size,groupPairs,maxWeight:Math.max(...weights),maxGroup:Math.max(...[...groups.values()].map(x=>x.length)),maxDist,tail:String(tail),minDiag:String(minD),minGersh:String(minG),badRows})
}
return results
}function augmented(map){
 const R=1,N=27,v=[],norm=x=>x.reduce((s,y)=>s+y*y,0);for(let s=0;s<2;s++)for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++)for(let z=-1;z<=1;z++)v.push({s,p:[x,y,z],K:x*x+y*y+z*z});
 const enc=(p,s)=>s*N+(p[0]+1)*9+(p[1]+1)*3+p[2]+1,pack=p=>String.fromCharCode(...p),decode=p=>[p.filter(x=>v[x].s===0).map(x=>v[x].p),p.filter(x=>v[x].s===1).map(x=>v[x].p)],gcd=(a,b)=>{a=a<0n?-a:a;while(b){let t=a%b;a=b;b=t}return a},Q=(a,b)=>{let aa=BigInt(a),bb=BigInt(b),g=gcd(aa,bb);return[aa/g,bb/g]},add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),out=new Map,receipt=[];
 for(let type of ['2,1,0','1,1,1','1,0,0']){
 const old=map.get(type),parents=old.map(ds=>ds.flatMap((v,s)=>v.map(p=>enc(p,s))).sort((a,b)=>a-b)),scores=new Map;
 for(let P of parents){let occ=new Set(P);for(let i=0;i<14;i++)for(let j=i+1;j<14;j++){let p=P[i],q=P[j],total=v[p].p.map((x,k)=>x+v[q].p[k]),chMap=new Map;
 for(let u=v[p].s*N;u<(v[p].s+1)*N;u++){let w=total.map((x,k)=>x-v[u].p[k]);if(w.some(x=>Math.abs(x)>1))continue;let z=enc(w,v[q].s);if(u===z||occ.has(u)||occ.has(z)||13-v[p].K-v[q].K+v[u].K+v[z].K!==15)continue;
 let D=norm(v[u].p.map((x,k)=>x-v[p].p[k]));if(!D)throw Error('zero');let c=P.filter((_,k)=>k!==i&&k!==j).concat([u,z]).sort((a,b)=>a-b),key=pack(c),term=Q(u<z?1:-1,D),e=chMap.get(key);chMap.set(key,{child:c,q:e?add(e.q,term):term})}
 for(let [key,e] of chMap){let t=Q(e.q[0]**2n,e.q[1]**2n);if(!t[0])continue;let r=scores.get(key);scores.set(key,{child:e.child,q:r?add(r.q,t):t})}
 }}
 let sorted=[...scores.entries()].sort((a,b)=>{let z=b[1].q[0]*a[1].q[1]-a[1].q[0]*b[1].q[1];return z<0n?-1:z>0n?1:a[0]<b[0]?-1:1}),pick=sorted.slice(0,16*parents.length);receipt.push({type,avail:sorted.length,N:pick.length,boundary:[pick.at(-1)[1].q.map(String),sorted[pick.length][1].q.map(String)]});out.set(type,old.concat(pick.map(x=>decode(x[1].child))))
 }
 return {out,receipt}}



function mixedCert(z,E){const abs=x=>x<0n?-x:x,max=a=>a.reduce((x,y)=>x>y?x:y),min=a=>a.reduce((x,y)=>x<y?x:y);return z.map(x=>{let C=x.Cmat.map(r=>r.map(BigInt)),N=27720n*10n**12n,S=BigInt(x.scale),n=x.n,V=BigInt(x.vl),du=BigInt(x.vu)-V,R=max(C.map(r=>r.reduce((s,v)=>s+abs(v),0n))),A=C.map((r,i)=>r.map((v,j)=>V*v+(i===j?27720n*(BigInt(x.KK[i])*(BigInt(x.k)-BigInt(x.a))+BigInt(x.self)-BigInt(x.b)):0n))),GL=x.GL.map(r=>r.map(BigInt)),GU=x.GU.map(r=>r.map(BigInt)),G=GL.map((r,i)=>r.map((v,j)=>i===j?GU[i][i]+BigInt(x.wTail[i]):(v+GU[i][j])/2n));for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j)G[i][i]+=max([abs(G[i][j]-GL[i][j]),abs(GU[i][j]-G[i][j])]);
let amin=min(A.map((r,i)=>r[i]-r.reduce((s,v,j)=>s+(i===j?0n:abs(v)),0n))),Q=2n**40n,L=Array.from({length:n},()=>new Float64Array(n)),ag=A.map((r,i)=>r.map((v,j)=>Number(v)/Number(N)+Number(G[i][j])/Number(S)));for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let v=ag[i][j];for(let k=0;k<j;k++)v-=L[i][k]*L[j][k];L[i][j]=i===j?Math.sqrt(v):v/L[j][j];if(!Number.isFinite(L[i][j]))throw Error('proposal fail')}
let Z=Array.from({length:n},()=>Array(n).fill(0n));for(let j=0;j<n;j++){let y=new Float64Array(n),w=new Float64Array(n);for(let i=0;i<n;i++){let v=Number(A[i][j])/Number(N);for(let k=0;k<i;k++)v-=L[i][k]*y[k];y[i]=v/L[i][i]}for(let i=n-1;i>=0;i--){let v=y[i];for(let k=i+1;k<n;k++)v-=L[k][i]*w[k];w[i]=v/L[i][i];let t=Math.round(w[i]*Number(Q));if(!Number.isSafeInteger(t))throw Error('round');Z[i][j]=BigInt(t)}}
let W=Z.map((r,i)=>r.map((v,j)=>(i===j?Q:0n)-v));let grams=(B,Y)=>{let BY=B.map(r=>Array.from({length:n},(_,j)=>r.reduce((s,v,k)=>s+v*Y[k][j],0n)));return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BY.reduce((s,r,k)=>s+Y[k][i]*r[j],0n)))};
let I=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?1n:0n)),WW=grams(I,W),normG=max(WW.map(r=>r.reduce((s,v)=>s+abs(v),0n))),WAW=grams(A,W),ZGZ=grams(G,Z),err=2n*(BigInt(Math.max(...x.KK))*27720n+du*R);let M=A.map((r,i)=>r.map((v,j)=>S*(Q*Q*(v+(i===j?27720n*(BigInt(x.KK[i])*BigInt(x.a)+BigInt(x.b)-E)-err:0n))-WAW[i][j])-N*ZGZ[i][j]));
function inertia(M){let p=M.map(r=>Float64Array.from(r,v=>Number(v)/Number(S*N*Q*Q))),l=Array.from({length:n},()=>new Float64Array(n)),perm=Array.from({length:n},(_,i)=>i);for(let i=0;i<n;i++){let j=i;for(let k=i+1;k<n;k++)if(Math.abs(p[k][k])>Math.abs(p[j][j]))j=k;if(i!==j){[p[i],p[j]]=[p[j],p[i]];[l[i],l[j]]=[l[j],l[i]];[perm[i],perm[j]]=[perm[j],perm[i]];for(let k=0;k<n;k++)[p[k][i],p[k][j]]=[p[k][j],p[k][i]]}let d=p[i][i];if(!Number.isFinite(d)||d===0)throw Error('zero');l[i][i]=1;for(let j=i+1;j<n;j++)l[j][i]=p[j][i]/d;for(let j=i+1;j<n;j++)for(let k=j;k<n;k++){p[k][j]-=l[j][i]*l[k][i]*d;p[j][k]=p[k][j]}}
let inv=Array.from({length:n},()=>new Float64Array(n)),B=Array.from({length:n},()=>Array(n).fill(0n));for(let i=0;i<n;i++){inv[i][i]=1;B[i][i]=Q;for(let j=0;j<i;j++){let v=0;for(let k=j;k<i;k++)v+=l[i][k]*inv[k][j];inv[i][j]=-v;let t=Math.round(-v*Number(Q));if(!Number.isSafeInteger(t))throw Error('inv');B[i][j]=BigInt(t)}}let P=perm.map(i=>perm.map(j=>M[i][j])),BP=B.map((r,i)=>P.map((_,j)=>r.slice(0,i+1).reduce((s,v,k)=>s+v*P[k][j],0n))),d=Array(n).fill(0n),rad=Array(n).fill(0n);for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let t=0n;for(let k=0;k<=j;k++)t+=BP[i][k]*B[j][k];if(i===j)d[i]=t;else {rad[i]+=abs(t);rad[j]+=abs(t)}}let mg=min(d.map((v,i)=>abs(v)-rad[i]));return {neg:d.filter(v=>v<0n).length,mg:String(mg),perm,B:B.map(r=>r.map(String)),d:d.map(String),rad:rad.map(String)}}
let ii=inertia(M);return {sh:x.sh,n,amin:String(amin),normGuard:String(Q*Q-normG),neg:ii.neg,margin:ii.mg,ok:amin>0n&&normG<=Q*Q&&ii.neg===0&&BigInt(ii.mg)>0n,den:String(S*N*Q*Q),A:A.map(r=>r.map(String)),G:G.map(r=>r.map(String)),Z:Z.map(r=>r.map(String)),M:M.map(r=>r.map(String)),ii}})}
console.log(mixedCert(directSchur(augmented(shellCensus().byTotal[13]).out,6,10n,8063464342292n,30n,-794801n,500000n,13,null,true,true),8063464342292n).map(({sh,n,amin,normGuard,neg,margin,ok})=>({sh,n,amin,normGuard,neg,margin,ok})));
