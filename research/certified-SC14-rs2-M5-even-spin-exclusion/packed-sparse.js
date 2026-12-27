function sparseSchur(sectors,R=4,r=9n,E=10915705907407n,donor=20n,Lnum=-402003n,Lden=500000n,Kparent=14,reps=null,mixed=false,refined=false){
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
const get=(a,i,j)=>a[i].get(j)||0n,acc=(a,i,j,v)=>{if(v)a[i].set(j,get(a,i,j)+v)};function encLink(i,k,num,den){if(!Number.isInteger(i)||i<0||i>=4096||k<0||k>=256||num< -128||num>=128||den<=0||den>=16384)throw Error('link range');let z=((i*256+k)*256+num+128)*16384+den;if(!Number.isSafeInteger(z)||decLink(z).join()!==[i,k,num,den].join())throw Error('link encoding');return z}function decLink(z){let den=z%16384;z=Math.floor(z/16384);let num=z%256-128;z=Math.floor(z/256);let k=z%256,i=Math.floor(z/256);return[i,k,num,den]}
let results=[];
for(let sh of reps){
 let parents=sectors.get(sh).map(ds=>ds.flatMap((v,s)=>v.map(p=>decode(p,s))).sort((a,b)=>b-a)),n=parents.length,pi=new Map(parents.map((P,i)=>[pack(P),i])),groups=new Map,children=new Map,H=Array.from({length:n},()=>new Map),GL=Array.from({length:n},()=>new Map),GU=Array.from({length:n},()=>new Map),diag=[],exchange=[],weights=Array(n).fill(0),wTail=Array(n).fill(0n),inside=0,excludedHF=0,lowLinks=0,highLinks=0,Knext=0,maxDist=0,groupPairs=0;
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
      if(ji!==undefined){if(H[i].has(ji))throw Error('duplicate H');H[i].set(ji,[num,den]);inside++;continue}
      let K=Kp-orbs[u].K-orbs[v].K+orbs[c].K+orbs[e].K;
      if(K===12){if(sh!=='0,0,0'||Kparent!==14)throw Error('unexpected HF');excludedHF++;continue}
      if(K<Kparent+2||K%2!==Kparent%2)throw Error('Q low');
      const code=encLink(i,K,num,den),prev=children.get(key);let D=dK(K)*BigInt(den*den),N=vu*vu*T*BigInt(num*num);acc(GL,i,i,F(N,D));acc(GU,i,i,C(N,D));if(prev!==undefined){const refs=Array.isArray(prev)?prev:[prev];for(let v of refs){let [j,K0,c,cd]=decLink(v);if(K!==K0||j===i)throw Error('duplicate finite');let D=dK(K)*BigInt(den*cd),N=vu*vu*T*BigInt(num*c),l=F(N,D),u=C(N,D);acc(GL,i,j,l);acc(GU,i,j,u);acc(GL,j,i,l);acc(GU,j,i,u)}if(Array.isArray(prev))prev.push(code);else children.set(key,[prev,code])}else children.set(key,code);lowLinks++;if(K===Kparent+2)Knext++;
    }
  }diag.push(d);exchange.push(ex)
 }
 for(let group of groups.values()){
  for(let x of group){weights[x.i]+=group.length;wTail[x.i]+=BigInt(group.length)*(refined?pt(x.Kp,norm(sub(orbs[x.u].p,orbs[x.v].p))):tail)}
  for(let z=0;z<group.length;z++)for(let w=z;w<group.length;w++){let A=group[z],B=group[w],v=kernel(A.u,A.v,B.u,B.v,A.sp),sg=A.sg*B.sg,lo=sg===1?v.lo:-v.hi,hi=sg===1?v.hi:-v.lo;acc(GL,A.i,B.i,lo);acc(GU,A.i,B.i,hi);if(z!==w){acc(GL,B.i,A.i,lo);acc(GU,B.i,A.i,hi)}else highLinks+=v.count;groupPairs++}
 }
 let minG=null,minD=null,badRows=0,rowMargins=[],diagTerms=[],offRadius=[],nonzero=0;
 for(let i=0;i<n;i++){let d=diag[i]-E*T-get(GU,i,i)-wTail[i],g=d,rad=0n;if(minD===null||d<minD)minD=d;let J=new Set([...H[i].keys(),...GL[i].keys(),...GU[i].keys()]);for(let j of J){if(i===j)continue;let [x,y]=H[i].get(j)||[0,1],[z,w]=H[j].get(i)||[0,1];if(x*w!==z*y||get(GL,i,j)!==get(GL,j,i)||get(GU,i,j)!==get(GU,j,i))throw Error('Hermitian');let l=F(BigInt(x)*(x<0?vu:vl)*T,BigInt(y))-get(GU,i,j),u=C(BigInt(x)*(x<0?vl:vu)*T,BigInt(y))-get(GL,i,j),a0=abs(l)>abs(u)?abs(l):abs(u);g-=a0;rad+=a0;nonzero++}if(g<=0n)badRows++;if(minG===null||g<minG)minG=g;rowMargins.push(String(g));diagTerms.push(String(d));offRadius.push(String(rad))}
 results.push({sh,n,scale:String(S),minGersh:String(minG),minDiag:String(minD),badRows,rowMargins,diagTerms,offRadius,nonzero,lowChildren:children.size,lowLinks,highLinks,groups:groups.size,groupPairs,inside,maxGroup:[...groups.values()].reduce((s,x)=>Math.max(s,x.length),0),maxDist,tail:String(tail),maxTail:String(wTail.reduce((x,y)=>x>y?x:y,0n))})
}
return results}
function M5even(){const v=[];for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++)for(let z=-2;z<=2;z++){let K=x*x+y*y+z*z;if(K<=4)v.push({p:[x,y,z],K})}v.sort((a,b)=>a.K-b.K||a.p.join().localeCompare(b.p.join()));function shells(n,max){let out=new Map;function rec(i,a,K){if(a.length===n){let l=out.get(K)||[];l.push(a.map(j=>v[j].p));out.set(K,l);return}const rem=n-a.length;for(let j=i;j<=v.length-rem;j++){let z=K;for(let k=0;k<rem;k++)z+=v[j+k].K;if(z>max)break;rec(j+1,a.concat(j),K+v[j].K)}}rec(0,[],0);return out}let up=shells(12,17),dn=shells(2,2),m=new Map;for(let [k,A]of up){let B=dn.get(18-k);if(!B)continue;for(let a of A)for(let b of B){let P=[0,1,2].map(i=>a.reduce((s,p)=>s+p[i],0)+b.reduce((s,p)=>s+p[i],0));if(P.reduce((s,x)=>s+x,0)%2)throw Error('parity');let key=P.join(','),r=m.get(key)||[];r.push([a,b]);m.set(key,r)}}return{map:m,counts:[...up].map(([k,v])=>[k,v.length]),down:[...dn].map(([k,v])=>[k,v.length])}}

if(typeof module!=='undefined')module.exports={M5even,sparseSchur};
