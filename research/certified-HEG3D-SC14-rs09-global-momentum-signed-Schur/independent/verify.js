// Independent SC14 odd: ascending determinant occupations, canonical pair Coulomb coefficient.
const MODE=typeof process!=='undefined'?process.argv[2]:'mixed';
const R=6,B=13,N=B**3,S=10n**12n,T=MODE==='plain'?1000000n:1000n,E=MODE==='plain'?BigInt(process.argv[3]):10915705907407n;
const fl=(n,d)=>n/d-(n<0n&&n%d?1n:0n),ce=(n,d)=>-fl(-n,d),abs=n=>n<0n?-n:n;
const k=1614483554378n,a=1130138488064n,b=-5298673333334n,vl=fl(819303063920n,9n),vu=ce(819303063925n,9n),self=fl(-51120767329625n,9n),D=K=>a*BigInt(K)+b-E;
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
 for(let m=6n;m<=64n;m++){let K=BigInt(Kp)+2n*m*m-BigInt(c)*m;if(K<15n)K=15n;let den=D(K);ck(den>0n,'tail D');out+=ce(vu*vu*T*(24n*m*m+2n),m**4n*den)}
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
 let W=M.map(x=>x.slice()),last=1n,piv=[];
 for(let i=0;i<n;i++){let p=W[i][i];piv.push(String(p));if(MODE==='plain'&&p<=0n)break;ck(p>0n,'positive pivot '+i);for(let j=i+1;j<n;j++)for(let l=j;l<n;l++){let t=W[j][l]*p-W[i][j]*W[i][l];ck(t%last===0n,'division');W[j][l]=t/last}last=p}
 return {sh,n,lowChildren:children.size,lowLinks,highLinks,inside,groups:groups.size,groupPairs,maxGroup:Math.max(...[...groups.values()].map(x=>x.length)),maxTail:String(tails.reduce((a,b)=>a>b?a:b,0n)),minDiag:String(minD),minGersh:String(minG),matrix:M.map(x=>x.map(String)),piv}
}
function run(sh){let c=census(),r=retained(c.sec.get(sh));return {census:{types:c.types,maps:c.maps,det:[...c.sec.values()].reduce((a,b)=>a+b.length,0),sectors:c.sec.size},selection:{avail:r.avail,N:r.N,boundary:r.boundary},proof:calculate(r.parents,sh)}}

function scalars(){const S=10n**50n,D=10n**12n,fl=(a,b)=>a/b-(a<0n&&a%b?1n:0n),ce=(a,b)=>-fl(-a,b);
function atan(q){let l=0n,h=0n;for(let i=0;i<64;i++){let d=BigInt(2*i+1)*q**BigInt(2*i+1);if(i%2){l-=ce(S,d);h-=fl(S,d)}else{l+=fl(S,d);h+=ce(S,d)}}return [l,h+ce(S,129n*q**129n)]}
let x=atan(5n),y=atan(239n),pL=16n*x[0]-4n*y[1],pU=16n*x[1]-4n*y[0];
function cb(n){let a=0n,b=10n*S;while(a+1n<b){let m=(a+b)/2n;if(m**3n<=n)a=m;else b=m}return[a,b]}
let Llo=cb(fl(56n*pL*S*S,3n))[0],Lhi=cb(ce(56n*pU*S*S,3n))[1];
let kL=fl(200n*pL*pL*D,Lhi*Lhi*81n),kU=ce(200n*pU*pU*D,Llo*Llo*81n),vL=fl(10n*S*S*D,pU*Lhi*9n),vU=ce(10n*S*S*D,pL*Llo*9n),self=fl(-2837297480n*70n*S*D,1000000000n*Llo*9n);
let k=fl(130773167904650n,81n),vl=fl(819303063920n,9n),vu=ce(819303063925n,9n),sel=fl(-51120767329625n,9n),a=fl(7n*k,10n),b=fl(-794801n*30n*D,500000n*9n),E=10915705907407n,T6=fl(3632587997352n*12643977891931902500362596n,1043177817425054333457294n),U=ce(6n*31042483647566n-2n*T6,9n);
if(k>kL||vl>vL||vu<vU||sel>self||E-U!==5000000000n)throw Error('scalar');
return Object.fromEntries(Object.entries({kL,kU,vL,vU,self,k,vl,vu,sel,a,b,E,T6,U,D15:15n*a+b-E,D17:17n*a+b-E}).map(([k,v])=>[k,String(v)]))}
if(typeof process!=='undefined'){
 if(MODE==='scalar')console.log(JSON.stringify(scalars(),null,2));
 else if(MODE==='plain'){let c=census(),sh=process.argv[4],ps=c.sec.get(sh),n=ps.length;let r=calculate(ps.slice(n/2).concat(ps.slice(0,n/2)),sh);console.log(JSON.stringify(r,null,2))}
 else console.log(JSON.stringify(run(process.argv[3]),null,2));
}