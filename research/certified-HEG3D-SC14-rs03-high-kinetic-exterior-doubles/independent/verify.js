function alt(p,mat,oldQ,C,G,expected,eq){
 const n2=v=>v.reduce((z,x)=>z+x*x,0),xyz=[],key=v=>v.join(",");
 for(let x=-5;x<=5;x++)for(let y=-5;y<=5;y++)for(let z=-5;z<=5;z++)if(x*x+y*y+z*z<=25)xyz.push([x,y,z]);
 xyz.sort((a,b)=>n2(a)-n2(b)||a[0]-b[0]||a[1]-b[1]||a[2]-b[2]);let O=xyz.length,sp=[...xyz,...xyz],k=sp.map(n2),spn=i=>+(i>=O),bits=sp.map((_,i)=>1n<<BigInt(i)),index=new Map(xyz.map((v,i)=>[key(v),i])),bi=new Map(bits.map((x,i)=>[x,i])),occ=m=>{let a=[];while(m){let b=m&-m;a.push(bi.get(b));m-=b}return a},mask=a=>a.reduce((s,i)=>s|bits[i],0n),hfA=sp.map((_,i)=>k[i]<=1?i:-1).filter(i=>i>=0),hf=mask(hfA);
 let transforms=[];for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j){let perm=[i,j,3-i-j];for(let signs=0;signs<8;signs++)for(let f=0;f<2;f++)transforms.push(sp.map((v,i)=>index.get(key(perm.map((t,l)=>v[t]*(signs>>l&1?-1:1))))+(spn(i)^f)*O))}
 function transform(a,map){let d=a.map(i=>map[i]),par=0;for(let i=0;i<d.length;i++)for(let j=0;j<i;j++)if(d[j]>d[i])par^=1;return [mask(d),par?-1:1]}
 let ch=transforms.map(t=>{let [m,s]=transform(hfA,t);if(m!==hf)throw Error("hf");return s});
 function orbit(rep){let a=occ(rep),m=new Map,zero=false;transforms.forEach((t,i)=>{let [d,s]=transform(a,t);s*=ch[i];if(m.has(d)&&m.get(d)!==s)zero=true;m.set(d,s)});return {m,zero};}
 let pMap=p.orb.map(v=>index.get(key(v))),oldO=p.orb.length,remap=s=>{let t=BigInt(s),a=[];for(let i=0;t;i++,t>>=1n)if(t&1n)a.push(pMap[i%oldO]+Math.floor(i/oldO)*O);return mask(a)},R=p.groups.map(g=>remap(g.rep)).concat(mat.groups.map(g=>remap(g.rep))),oldG=R.length;R.push(...G.map(g=>BigInt(g.rep)));
 let states=new Map,sz=[],Ks=[];for(let [i,r]of R.entries()){let {m,zero}=orbit(r);if(zero||m.get(r)!==1)throw Error("orbit");let K=occ(r).reduce((z,j)=>z+k[j],0);if(i<oldG?(m.size!==mat.sz[i]||K!==mat.K[i]):(m.size!==G[i-oldG].size||K!==G[i-oldG].K||[...m.keys()].some(x=>x<r)))throw Error("group");sz.push(m.size);Ks.push(K);for(let [x,s]of m){if(states.has(x))throw Error("dupe");let a=occ(x);if(a.length!==14||a.filter(j=>j<O).length!==7||a.reduce((u,j)=>u.map((v,l)=>v+sp[j][l]),[0,0,0]).some(x=>x)||a.reduce((z,j)=>z+k[j],0)!==K)throw Error("physics");states.set(x,[i,s])}}
 const gcd=(a,b)=>b?gcd(b,a%b):a;let D=1n;for(let d=2n;d<=100n;d++)D=D*d/gcd(D,d);let dd=(i,j)=>sp[i].reduce((z,x,l)=>z+(x-sp[j][l])**2,0),inv=Array.from({length:101},(_,i)=>i?D/BigInt(i):0n);
 // Precompute momentum/spin matched unordered pair list by total vector and spin count.
 let pair=new Map;for(let i=0;i<sp.length;i++)for(let j=i+1;j<sp.length;j++){let tag=key(sp[i].map((x,l)=>x+sp[j][l]))+":"+ (spn(i)+spn(j));if(!pair.has(tag))pair.set(tag,[]);pair.get(tag).push([i,j,bits[i]|bits[j]])}
 let pairs=(a,b)=>pair.get(key(sp[a].map((x,l)=>x+sp[b][l]))+":"+(spn(a)+spn(b)));
 // Independent complete high exterior double census
 let ext=new Set;for(let i=0;i<14;i++)for(let j=i+1;j<14;j++)for(let [c,d,b] of pairs(hfA[i],hfA[j]))if(!(hf&b)&&Math.max(k[c],k[d])>12){let x=hf^bits[hfA[i]]^bits[hfA[j]]^b;if(ext.has(x))throw Error("dup ext");ext.add(x);}
 let nullWords=0,nullOrbits=0,seen=new Set;for(let x of ext){if(seen.has(x))continue;let {m,zero}=orbit(x);for(let y of m.keys()){if(!ext.has(y)||seen.has(y))throw Error("partition");seen.add(y);if(zero?states.has(y):(!states.has(y)||states.get(y)[0]<oldG))throw Error("coverage")}if(zero){nullWords+=m.size;nullOrbits++}}
 let q=oldQ.q.map(BigInt),rows=[],candidates=0,cancels=0,links=0,checked=0,newEntries=0;
 for(let i=oldG;i<R.length;i++){let x=R[i],a=occ(x),row=Array(R.length).fill(0n),diag=0n;for(let j=0;j<14;j++)for(let l=j+1;l<14;l++)if(spn(a[j])===spn(a[l]))diag-=inv[dd(a[j],a[l])];row[i]=diag;
 for(let j=0;j<14;j++)for(let l=j+1;l<14;l++){let u=a[j],v=a[l],rest=x^bits[u]^bits[v],aa=a.filter((_,t)=>t!==j&&t!==l);
 for(let [c,d,b]of pairs(u,v)){if(x&b)continue;let out=states.get(rest|b);if(!out)continue;candidates++;
 let t=(spn(u)===spn(c)&&spn(v)===spn(d)?inv[dd(u,c)]:0n)-(spn(u)===spn(d)&&spn(v)===spn(c)?inv[dd(u,d)]:0n);
 if(!t){cancels++;continue;}let par=(j+l-1+aa.filter(z=>z<c).length+aa.filter(z=>z<d).length)%2;row[out[0]]+=(par?-t:t)*BigInt(out[1]);links++;
 }}
 let r=row.slice(0,oldG).reduce((s,v,j)=>s+q[j]*v,0n),rh=row[0]*q[0],ref=expected[i-oldG],den=( (BigInt(C.k)+BigInt(C.ku))*BigInt(Ks[i])+BigInt(C.self)+BigInt(C.su)-2n*149756153062972n)*D+(BigInt(C.vl)+BigInt(C.vu))*diag;
 if(r!==BigInt(ref.r)||rh!==BigInt(ref.rh)||diag!==BigInt(ref.diag)||den!==BigInt(ref.den))throw Error("row metadata "+i);let nr=Array(G.length).fill(0n);for(let [j,num,de]of ref.n){if(D%BigInt(de))throw Error("den");nr[j]=D/BigInt(de)*BigInt(num);newEntries++}
 for(let j=0;j<G.length;j++){if(row[oldG+j]!==nr[j])throw Error("new matrix "+i+","+j);checked++}
 let qN=-(BigInt(C.vl)+BigInt(C.vu))*r/den,qH=-(BigInt(C.vl)+BigInt(C.vu))*rh/den;if(den<=0n||qN!==BigInt(eq.qNew[i-oldG])||qH!==BigInt(eq.qHF[i-oldG]))throw Error("proposal");
 rows.push({r,rh,diag,den,n:row.slice(oldG),qN,qH});
 }
 let oldN=0n,oldK=0n,oldX=0n;for(let i=0;i<oldG;i++){let s=BigInt(sz[i]),v=q[i];oldN+=s*v*v;oldK+=s*v*v*BigInt(Ks[i]);oldX+=s*v*mat.A[i].reduce((z,t,j)=>z+BigInt(t)*q[j],0n)}
 oldX*=D/BigInt(mat.D);let herm=0;for(let i=0;i<G.length;i++)for(let j=0;j<G.length;j++){if(BigInt(sz[i+oldG])*rows[i].n[j]!==BigInt(sz[j+oldG])*rows[j].n[i])throw Error("herm");herm++}
 let fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b);
 function energy(v){let N=oldN,K=oldK,X=oldX;for(let i=0;i<G.length;i++){let s=BigInt(sz[i+oldG]),x=v[i];N+=s*x*x;K+=s*x*x*BigInt(Ks[i+oldG]);X+=2n*s*x*rows[i].r;for(let j=0;j<G.length;j++)X+=s*x*v[j]*rows[i].n[j]}
 let lo=BigInt(C.k)*K*D+BigInt(X>=0n?C.vl:C.vu)*X+BigInt(C.self)*N*D,hi=BigInt(C.ku)*K*D+BigInt(X>=0n?C.vu:C.vl)*X+BigInt(C.su)*N*D;
 return {N,K,X,E:[fl(lo,N*D),ce(hi,N*D)]};}
 return JSON.parse(JSON.stringify({O,D,oldG,oldStates:sz.slice(0,oldG).reduce((a,b)=>a+b),newWords:ext.size,nullWords,nullOrbits,nStates:states.size,nOrbits:R.length,candidates,cancels,links,checked,newEntries,herm,base:energy(rows.map(()=>0n)),residual:energy(rows.map(r=>r.qN)),HF:energy(rows.map(r=>r.qH))},(_,v)=>typeof v==="bigint"?String(v):v))
}
const a=process.argv.slice(2).map(x=>JSON.parse(require("fs").readFileSync(x,"utf8"))); console.log(JSON.stringify(alt(a[0],a[1],a[2].find(x=>x.r10===3),a[3].find(x=>x.r10===3),a[4],a[6].map((x,i)=>({...x,n:a[5][i].n})),a[7]),null,2));
