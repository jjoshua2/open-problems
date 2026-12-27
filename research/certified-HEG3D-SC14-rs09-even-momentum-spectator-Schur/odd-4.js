function d14compute(sec,r,E,R,requested){
const B=2*R+1,N=B**3,S=10n**12n,P=1000n,F=(a,b)=>a/b-(a<0n&&a%b?1n:0n),C=(a,b)=>a/b+(a>0n&&a%b?1n:0n),abs=x=>x<0n?-x:x,k=F(130773167904650n,r*r),vl=F(819303063920n,r),vu=C(819303063925n,r),self=F(-51120767329625n,r),a=F((30n-r)*k,30n),b=F(-794801n*30n*S,500000n*r),dK=K=>a*BigInt(K)+b-E;
const norm=v=>v.reduce((t,x)=>t+x*x,0),sub=(a,b)=>a.map((x,i)=>x-b[i]),add=(a,b)=>a.map((x,i)=>x+b[i]),pk=v=>v.join(",");
let coords=[],spin=[],nn=[],low=[];for(let s=0;s<2;s++)for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let z=-R;z<=R;z++){coords.push([x,y,z]);spin.push(s);nn.push(x*x+y*y+z*z);low.push(Math.max(Math.abs(x),Math.abs(y),Math.abs(z))<=1)}
const enc=(p,s)=>s*N+(p[0]+R)*B*B+(p[1]+R)*B+p[2]+R,key=p=>String.fromCharCode(...p),lowIds=[[],[]];for(let q=0;q<coords.length;q++)if(low[q])lowIds[spin[q]].push(q);
let hhCache=new Map,hhOut=new Map,call=0,cacheHits=0;
function coef(p,q,u,w){let d1=norm(sub(coords[u],coords[p]));if(!d1)throw Error("zero d");if(spin[p]!==spin[q])return[1,d1];let d2=norm(sub(coords[u],coords[q]));if(!d2)throw Error("zero ex");return[d2-d1,d1*d2]}
function highOutputs(p,q,sp){let ky=String.fromCharCode(p,q,sp),v=hhOut.get(ky);if(v)return v;let s=add(coords[p],coords[q]),outs=[];for(let u=spin[p]*N;u<(spin[p]+1)*N;u++){if(low[u])continue;let w=sub(s,coords[u]);if(w.some(x=>Math.abs(x)>R))continue;let v=enc(w,spin[q]);if(low[v]||u>=v)continue;let [n,d]=coef(p,q,u,v);if(!n)continue;let K=sp+nn[u]+nn[v];if(K<15||K%2!==1)throw Error("high child K");outs.push([u,v,K,n,d])}hhOut.set(ky,outs);return outs}
function kernel(p,q,u,w,sp){let l=String.fromCharCode(p,q),m=String.fromCharCode(u,w),ky=String.fromCharCode(sp)+(l<m?l+m:m+l);if(hhCache.has(ky)){cacheHits++;return hhCache.get(ky)}call++;
 if(spin[p]!==spin[u]||spin[q]!==spin[w]||pk(add(coords[p],coords[q]))!==pk(add(coords[u],coords[w])))throw Error("incompatible spectator group");
 let lo=0n,hi=0n,count=0;
 for(let [c,e,K,n,d] of highOutputs(p,q,sp)){let [v,x]=coef(u,w,c,e);if(!v)continue;let num=vu*vu*BigInt(n)*BigInt(v)*P,den=dK(K)*BigInt(d)*BigInt(x);if(den<=0n)throw Error("Q");lo+=F(num,den);hi+=C(num,den);count++}
 let ret={lo,hi,count};hhCache.set(ky,ret);return ret}
function tailPerPair(Kp=13,dist=9){let cc=0;while(cc*cc<4*dist)cc++;if(cc>6)throw Error('parent radius');let c=BigInt(cc),sum=0n;for(let m=BigInt(R);m<=64n;m++){let K=BigInt(Kp)+2n*m*m-c*m;if(K<15n)K=15n;let den=dK(K);if(den<=0n)throw Error("tail guard");sum+=C(vu*vu*BigInt(24n*m*m+2n)*P,m**4n*den)}if(2n*dK(BigInt(Kp)+2n*65n**2n-c*65n)<a*65n**2n)throw Error("tail integration");return sum+C(vu*vu*52n*P,3n*a*64n**3n)}
const tp=tailPerPair(),tailCache=new Map();function pt(K,dist){let id=String(K)+','+String(dist);if(!tailCache.has(id))tailCache.set(id,tailPerPair(K,dist));return tailCache.get(id)}
function run(sh){const ds=sec.get(sh),parents=ds.map(o=>o.flatMap((v,s)=>v.map(p=>enc(p,s))).sort((a,b)=>a-b)),n=parents.length,pMap=new Map(parents.map((p,i)=>[key(p),i])),groups=new Map,weights=Array(n).fill(0),wTail=Array(n).fill(0n),children=new Map,diag=[],H=Array.from({length:n},()=>Array(n).fill(null)),GL=Array.from({length:n},()=>Array(n).fill(0n)),GU=Array.from({length:n},()=>Array(n).fill(0n));let links=0,inside=0,excludedHF=0,highLinks=0,groupPairs=0,K16=0;
for(let i=0;i<n;i++){
 let p=parents[i],occ=new Set(p),Kp=p.reduce((s,i)=>s+nn[i],0),di=BigInt(Kp)*k*P+self*P;
 if((Kp!==13&&Kp!==15)||pk(p.reduce((s,i)=>add(s,coords[i]),[0,0,0]))!==sh)throw Error("bad parent");
 for(let j=0;j<14;j++)for(let l=j+1;l<14;l++){
  let u=p[j],v=p[l],s0=((j+l-1)%2?-1:1),spect=p.filter((_,x)=>x!==j&&x!==l),gkey=key(spect),group=groups.get(gkey);if(!group){group=[];groups.set(gkey,group)}group.push({i,u,v,s0,sp:Kp-nn[u]-nn[v]});
  if(spin[u]===spin[v])di-=C(vu*P,BigInt(norm(sub(coords[u],coords[v]))));
  let sum=add(coords[u],coords[v]),cand=new Set(lowIds[spin[u]]);
  for(let e of lowIds[spin[v]]){let q=sub(sum,coords[e]);if(q.some(x=>Math.abs(x)>R))continue;cand.add(enc(q,spin[u]))}
  for(let c of cand){if(occ.has(c))continue;let w=sub(sum,coords[c]);if(w.some(x=>Math.abs(x)>R))continue;let e=enc(w,spin[v]);if(c>=e||occ.has(e))continue;if(!low[c]&&!low[e])throw Error("partition");let [num,den]=coef(u,v,c,e);if(!num)continue;let ch=spect.slice(),sg=s0;for(let x of [e,c]){let t=ch.findIndex(y=>y>x);if(t<0)t=ch.length;if(t%2)sg=-sg;ch.splice(t,0,x)}num*=sg;let code=key(ch),ji=pMap.get(code);
  if(ji!==undefined){if(H[i][ji]!==null)throw Error("duplicate internal");H[i][ji]=[num,den];inside++;continue}
  let K=Kp-nn[u]-nn[v]+nn[c]+nn[e];if(K===12){if(sh!=="0,0,0")throw Error("HF mismatch");excludedHF++;continue}
  if(K<15||K%2!==1)throw Error("Q K");let z=children.get(code);if(!z){z={K,vs:[]};children.set(code,z)}if(z.K!==K||z.vs.some(t=>t[0]===i))throw Error("child duplicate");z.vs.push([i,num,den]);links++;if(K===15)K16++;
  }
 }diag.push(di)
}
for(let group of groups.values()){
 for(let e of group){weights[e.i]+=group.length;wTail[e.i]+=BigInt(group.length)*pt(e.sp+nn[e.u]+nn[e.v],norm(sub(coords[e.u],coords[e.v])))}
 for(let j=0;j<group.length;j++){let x=group[j];for(let l=j;l<group.length;l++){let y=group[l];if(x.sp!==y.sp)throw Error('spectator K mismatch');let w=kernel(x.u,x.v,y.u,y.v,x.sp),sg=x.s0*y.s0,lo=sg>0?w.lo:-w.hi,hi=sg>0?w.hi:-w.lo;GL[x.i][y.i]+=lo;GU[x.i][y.i]+=hi;if(j!==l){GL[y.i][x.i]+=lo;GU[y.i][x.i]+=hi}groupPairs++;if(j===l)highLinks+=w.count}}
}
for(let z of children.values()){let d=dK(z.K);for(let [i,x,m] of z.vs)for(let [j,y,n0] of z.vs){let num=vu*vu*BigInt(x)*BigInt(y)*P,q=d*BigInt(m)*BigInt(n0);GL[i][j]+=F(num,q);GU[i][j]+=C(num,q)}}
let margin=[],diagLo=[],matrix=Array.from({length:n},()=>Array(n).fill(0n));for(let i=0;i<n;i++){let d=diag[i]-E*P-GU[i][i]-wTail[i];diagLo.push(d);let sum=d,rad=0n;for(let j=0;j<n;j++){if(i===j)continue;let [u,v]=H[i][j]||[0,1],[x,y]=H[j][i]||[0,1];if(u*y!==x*v||GL[i][j]!==GL[j][i]||GU[i][j]!==GU[j][i])throw Error("Hermitian");let lo=F(BigInt(u)*(u<0?vu:vl)*P,BigInt(v))-GU[i][j],hi=C(BigInt(u)*(u<0?vl:vu)*P,BigInt(v))-GL[i][j];sum-=abs(lo)>abs(hi)?abs(lo):abs(hi);let m=F(lo+hi,2n);rad+=abs(lo-m)>abs(hi-m)?abs(lo-m):abs(hi-m);matrix[i][j]=m;}margin.push(sum);matrix[i][i]=d-rad}
let min=margin.reduce((x,y)=>x<y?x:y),mnD=diagLo.reduce((x,y)=>x<y?x:y);return {sh,n,children:children.size,links,inside,excludedHF,K16,groups:groups.size,groupPairs,highLinks,maxWeight:Math.max(...weights),maxGroup:Math.max(...[...groups.values()].map(x=>x.length)),cache:hhCache.size,cacheHits,tailPerPair:String(tp),maxTail:wTail.reduce((x,y)=>x>y?x:y,0n).toString(),minDiag:String(mnD),minGersh:String(min),badRows:margin.filter(x=>x<=0n).length,matrix:matrix.map(r=>r.map(String)),margins:margin.map(String)}
}
return requested.map(sh=>{let out=run(sh);console.log(Object.fromEntries(Object.entries(out).filter(([k])=>!["matrix","margins"].includes(k))));return out})
}