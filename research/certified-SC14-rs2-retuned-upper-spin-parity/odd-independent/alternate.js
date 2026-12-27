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
function collective(sectors,R,E,sh,parts=4){
const r=20n,donor=108977639920n,Lnum=-2384403000000n,Kparent=13,mixed=true,refined=true;const B=2*R+1,N=B**3,F=(n,d)=>n/d-(n<0n&&n%d?1n:0n),C=(n,d)=>-F(-n,d),abs=n=>n<0n?-n:n,Sn=10n**12n,T=mixed?1000n:10n**6n,S=Sn*T,k=F(130773167904650n,r*r),vl=F(819303063920n,r),vu=C(819303063925n,r),self=F(-51120767329625n,r),a=donor,b=Lnum,dK=K=>a*BigInt(K)+b-E;
const norm=x=>x.reduce((s,y)=>s+y*y,0),sum=(x,y)=>x.map((v,i)=>v+y[i]),sub=(x,y)=>x.map((v,i)=>v-y[i]),pk=x=>x.join(',');
const orbs=[];for(let s=0;s<2;s++)for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let z=-R;z<=R;z++){let p=[x,y,z];orbs.push({s,p,K:norm(p),hi:Math.max(...p.map(Math.abs))>1, id:orbs.length})}
const decode=(v,s)=>s*N+(v[0]+R)*B*B+(v[1]+R)*B+v[2]+R;
const gcd=(x,y)=>{x=Math.abs(x);y=Math.abs(y);while(y){let t=x%y;x=y;y=t}return x},pack=v=>String.fromCharCode(...v);
let Pcache=new Map,Kcache=new Map;
function outputs(p,q){
let key=p*orbs.length+q,old=Pcache.get(key);if(old)return old;let P=orbs[p],Q=orbs[q],total=sum(P.p,Q.p),out=new Map;for(let u=P.s*N;u<(P.s+1)*N;u++){let v0=sub(total,orbs[u].p);if(v0.some(x=>Math.abs(x)>R))continue;let v=decode(v0,Q.s);if(u>=v||u===p||u===q||v===p||v===q)continue;let d=norm(sub(orbs[u].p,P.p)),e=P.s===Q.s?norm(sub(orbs[v].p,P.p)):0;if(!d||P.s===Q.s&&!e)throw Error("zero transfer");let num=e?e-d:1,den=e?d*e:d;if(!num)continue;let g=gcd(num,den);out.set(u*orbs.length+v,{i:u,j:v,num:num/g,den:den/g,hi:orbs[u].hi&&orbs[v].hi})}Pcache.set(key,out);return out}
function kernel(u,v,p,q,sp){
 let x=u*orbs.length+v,y=p*orbs.length+q,ky=sp+':'+Math.min(x,y)+':'+Math.max(x,y);if(Kcache.has(ky))return Kcache.get(ky);
 if(orbs[u].s!==orbs[p].s||orbs[v].s!==orbs[q].s||pk(sum(orbs[u].p,orbs[v].p))!==pk(sum(orbs[p].p,orbs[q].p)))throw Error('incompatible');
 let lo=0n,hi=0n,count=0;let A=outputs(u,v),B=outputs(p,q);
 for(let [key,x] of A){if(!x.hi)continue;let y=B.get(key);if(!y)continue;let K=sp+orbs[x.i].K+orbs[x.j].K,D=dK(K)*BigInt(x.den*y.den);if(K<Kparent+2||D<=0n||K%2!==Kparent%2)throw Error('Q high');let N=vu*vu*T*BigInt(x.num*y.num);lo+=F(N,D);hi+=C(N,D);count++}
 let v0={lo,hi,count};Kcache.set(ky,v0);return v0
}
function getTail(Kp,cc){let out=0n;for(let m=BigInt(R);m<=64n;m++){let K=BigInt(Kp)+2n*m*m-BigInt(cc)*m;if(K<BigInt(Kparent+2))K=BigInt(Kparent+2);let D=dK(K);if(D<=0n)throw Error('tail');out+=C(vu*vu*(24n*m*m+2n)*T,m**4n*D)}if(2n*dK(BigInt(Kp)+2n*65n*65n-BigInt(cc)*65n)<a*65n*65n)throw Error('tailguard');return out+C(vu*vu*52n*T,3n*a*64n**3n)}
let tail=getTail(Kparent,mixed&&!refined?7:6),tc=new Map;function pt(k,dist){let c=0;while(c*c<4*dist)c++;let p=k+':'+c;if(!tc.has(p))tc.set(p,getTail(k,c));return tc.get(p)}

const L=27720n,lo=sectors.get(sh).map(ds=>ds.flatMap((v,s)=>v.map(p=>decode(p,s))).sort((a,b)=>a-b)),m=lo.length,nc=2*m,parents=lo.slice(),pi=new Map(lo.map((P,i)=>[pack(P),i])),W=lo.map((P,i)=>[[i,L]]),K=lo.map(()=>13);
function links(P,fn){let occ=new Set(P),Kp=P.reduce((a,p)=>a+orbs[p].K,0);for(let j=0;j<14;j++)for(let l=j+1;l<14;l++){let u=P[j],v=P[l],ss=P.filter((_,k)=>k!==j&&k!==l),sg=(l+j)%2===0?-1:1,sp=Kp-orbs[u].K-orbs[v].K;fn({u,v,ss,sg,sp,Kp,occ})}}
function childOf(x,rec){let {ss,occ,sg,sp}=x,{i:c,j:e,num,den}=rec;if(occ.has(c)||occ.has(e))return null;let child=ss.slice(),s=sg;for(let z of [e,c]){let at=child.findIndex(y=>y>z);if(at<0)at=child.length;if(at%2)s=-s;child.splice(at,0,z)}return {child,key:pack(child),num:s*num,den,K:sp+orbs[c].K+orbs[e].K}}
for(let i=0;i<m;i++)links(lo[i],x=>{for(let rec of outputs(x.u,x.v).values()){if(orbs[rec.i].hi||orbs[rec.j].hi)continue;let y=childOf(x,rec);if(!y||y.K!==15)continue;let j=pi.get(y.key);if(j===undefined){j=parents.length;pi.set(y.key,j);parents.push(y.child);W.push([]);K.push(15)}let num=BigInt(y.num)*L,den=BigInt(y.den);if(num%den)throw Error('W denom');if(W[j].some(([k])=>k===m+i))throw Error('duplicate W');W[j].push([m+i,num/den])}});
let matrix=()=>Array.from({length:nc},()=>Array(nc).fill(0n)),GL=matrix(),GU=matrix(),GT=matrix(),J=matrix(),KJ=matrix(),CS=matrix(),CU=Array.from({length:parents.length},()=>Array(nc).fill(0n)),groups=new Map;
function outer(A,B,lo,hi,ML=GL,MU=GU){for(let [i,u]of A)for(let [j,v]of B){let w=u*v;ML[i][j]+=w*(w>=0n?lo:hi);MU[i][j]+=w*(w>=0n?hi:lo)}}
function exouter(A,B,w,M){for(let [i,u]of A)for(let [j,v]of B)M[i][j]+=u*v*w}
for(let i=0;i<parents.length;i++){exouter(W[i],W[i],1n,J);exouter(W[i],W[i],BigInt(K[i]),KJ);let ex=0n;links(parents[i],x=>{if(orbs[x.u].s===orbs[x.v].s){let d=BigInt(norm(sub(orbs[x.u].p,orbs[x.v].p)));if(L%d)throw Error('ex');ex-=L/d}let key=pack(x.ss),g=groups.get(key)||[];g.push({...x,i});groups.set(key,g)});for(let [j,v]of W[i])CU[i][j]+=ex*v}
let highLinks=0,groupPairs=0;for(let group of groups.values()){for(let x of group){let t=BigInt(group.length)*pt(x.Kp,norm(sub(orbs[x.u].p,orbs[x.v].p)));exouter(W[x.i],W[x.i],t,GT)}for(let z=0;z<group.length;z++)for(let w=z;w<group.length;w++){let A=group[z],B=group[w],v=kernel(A.u,A.v,B.u,B.v,A.sp),sg=A.sg*B.sg,lo=sg===1?v.lo:-v.hi,hi=sg===1?v.hi:-v.lo;outer(W[A.i],W[B.i],lo,hi);if(z!==w)outer(W[B.i],W[A.i],lo,hi);else highLinks+=v.count;groupPairs++}}
let lowChildren=0,lowLinks=0,inside=0;for(let part=0;part<parts;part++){let children=new Map;for(let i=0;i<parents.length;i++)links(parents[i],x=>{for(let rec of outputs(x.u,x.v).values()){if(rec.hi)continue;let y=childOf(x,rec);if(!y)continue;let j=pi.get(y.key);if(j!==undefined){if(part===0){let a=BigInt(y.num)*L,b=BigInt(y.den);if(a%b)throw Error('H denom');for(let [k,v]of W[j])CU[i][k]+=a/b*v;inside++}continue}if(y.K<15||y.K%2!==1)throw Error('Q low');let hash=0;for(let h of y.child)hash=(Math.imul(hash,16777619)^h)>>>0;if(hash%parts!==part)continue;let ent=children.get(y.key)||{K:y.K,V:[]};if(ent.K!==y.K)throw Error('K');ent.V.push([i,y.num,y.den]);children.set(y.key,ent);lowLinks++}});for(let {K,V} of children.values())for(let [i,b,bd] of V)for(let [j,c,cd] of V){let N=vu*vu*T*BigInt(b*c),D=dK(K)*BigInt(bd*cd);outer(W[i],W[j],F(N,D),C(N,D))}lowChildren+=children.size}
for(let i=0;i<parents.length;i++)for(let [j,v]of W[i])for(let k=0;k<nc;k++)CS[j][k]+=v*CU[i][k];
for(let i=0;i<nc;i++)for(let j=0;j<nc;j++)if(CS[i][j]!==CS[j][i]||GL[i][j]!==GL[j][i]||GU[i][j]!==GU[j][i]||GT[i][j]!==GT[j][i])throw Error('Hermitian');
let out={sh,R,E:String(E),m,n:parents.length,parts,highLinks,lowLinks,lowChildren,groupPairs,groups:groups.size,inside,scale:String(S),L:String(L),CS,J,KJ,GL,GU,GT,CU,W,K};return JSON.parse(JSON.stringify(out,(_,v)=>typeof v==='bigint'?String(v):v))
}
function altCert(z,w){
const n=2*z.m,m=z.m,L=BigInt(z.L),S=BigInt(z.scale),F=10n**12n,E=BigInt(z.E),a=108977639920n,b=-2384403000000n,k=326932919761n,vl=40965153196n,vu=40965153197n,self=-2556038366482n,Q=2n**40n,QY=2n**24n,Gden=10n**24n,AD=L**3n*F,abs=x=>x<0n?-x:x,max=a=>a.reduce((x,y)=>x>y?x:y),floor=(x,y)=>x/y-(x<0n&&x%y?1n:0n),ceil=(x,y)=>-floor(-x,y),mat=t=>t.map(r=>r.map(BigInt)),J=mat(z.J),KJ=mat(z.KJ),CS=mat(z.CS),CU=mat(z.CU),GL=mat(z.GL),GU=mat(z.GU),GT=mat(z.GT),W=z.W.map(r=>r.map(([i,v])=>[i,BigInt(v)])),Y=mat(w.Y),Z=mat(w.Z);
const ck=(x,m)=>{if(!x)throw Error(m)},same=(a,b)=>JSON.stringify(a,(_,x)=>typeof x==="bigint"?String(x):x)===JSON.stringify(b);
let RG=Array.from({length:n},()=>Array(n).fill(0n));for(let i=m;i<z.n;i++){let r=CU[i].map((v,j)=>v*QY-W[i].reduce((s,[k,x])=>{ck(k>=m,"support");return s+x*Y[k-m][j]},0n));for(let j=0;j<n;j++)for(let k=0;k<n;k++)RG[j][k]+=r[j]*r[k]}
ck(same(RG,w.RG),"RG mismatch");let denRes=F*(15n*a+b-E)*L**4n*QY*QY,denExt=S*L*L,lo=GL.map((r,i)=>r.map((v,j)=>floor((v+GT[i][j])*Gden,denExt)+floor(vu*vu*RG[i][j]*Gden,denRes))),hi=GU.map((r,i)=>r.map((v,j)=>ceil((v+GT[i][j])*Gden,denExt)+ceil(vu*vu*RG[i][j]*Gden,denRes)));
let G=lo.map((r,i)=>r.map((v,j)=>i===j?hi[i][i]:(v+hi[i][j])/2n));for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j)G[i][i]+=max([abs(G[i][j]-lo[i][j]),abs(hi[i][j]-G[i][j])]);
let A=J.map((r,i)=>r.map((v,j)=>L*((k-a)*KJ[i][j]+(self-b)*v)+vl*CS[i][j])),D=J.map((r,i)=>r.map((v,j)=>L*(a*KJ[i][j]+(b-E)*v))),V=Z.map((r,i)=>r.map((v,j)=>(i===j?Q:0n)-v));
function congr(B,X){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>{let t=0n;for(let k=0;k<n;k++)for(let l=0;l<n;l++)t+=X[k][i]*B[k][l]*X[l][j];return t}))}
let I=J.map((r,i)=>r.map((v,j)=>BigInt(i===j))),normG=max(congr(I,V).map(r=>r.reduce((s,v)=>s+abs(v),0n))),GM=congr(J,V),metricShift=J.map((r,i)=>r.map((v,j)=>Q*Q*v-GM[i][j])),eps=max(KJ.map((r,i)=>r.reduce((s,v,j)=>s+L*abs(v)+abs(CS[i][j]),0n))),err=eps*(Q*Q+normG),Ac=A.map((r,i)=>r.map((v,j)=>v-(i===j?eps:0n))),VAV=congr(A,V),ZGZ=congr(G,Z),M=A.map((r,i)=>r.map((v,j)=>Gden*(Q*Q*(v+D[i][j])-VAV[i][j]-(i===j?err:0n))-AD*ZGZ[i][j]));
for(let [x,y]of [[J,w.metric],[A,w.A],[D,w.D],[G,w.Gb],[M,w.M]])ck(same(x,y),"matrix mismatch");ck(String(eps)===w.eps&&String(err)===w.err,"eps mismatch");
function inertia(B){let R=B.map((r,i)=>r.slice(0,i+1)),p=1n,ds=[];for(let k=0;k<n;k++){let v=R[k][k];ck(v>0n,"pivot");ds.push(String(v));for(let i=k+1;i<n;i++)for(let j=k+1;j<=i;j++){let t=R[i][j]*v-R[i][k]*R[j][k];ck(t%p===0n,"division");R[i][j]=t/p}p=v}return{ok:true,ds}}
let guards={metric:inertia(J),metricShift:inertia(metricShift),A:inertia(Ac),M:inertia(M)};ck(JSON.stringify(guards)===JSON.stringify(w.guards),"pivots mismatch");
let counters={lowChildren:z.lowChildren,lowLinks:z.lowLinks,highLinks:z.highLinks,groups:z.groups,groupPairs:z.groupPairs,inside:z.inside};ck(JSON.stringify(counters)===JSON.stringify(w.counters)&&z.n===w.n,"counters mismatch");return{sh:z.sh,n:z.n,compressed:n,counters,guards,eps:String(eps),err:String(err),allMatricesMatch:true}
}
if(typeof require!=="undefined"){const fs=require("fs"),d=process.argv[2]||".",name=process.argv[3];if(!["100","111","210"].includes(name))throw Error("choose sector");let z=collective(shellCensus().byTotal[13],4,-760000000000n,name.split("").join(","),name==="210"?3:name==="100"?7:5),w=JSON.parse(fs.readFileSync(d+"/rows-"+name+".json","utf8"));console.log(JSON.stringify(altCert(z,w),null,2))}
