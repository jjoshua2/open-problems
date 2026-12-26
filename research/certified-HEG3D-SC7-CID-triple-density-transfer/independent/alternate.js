function altBuild(C, triples=false){
 const k=[];for(let n=0;n<=C;n++)for(let x=-Math.floor(Math.sqrt(C));x<=Math.floor(Math.sqrt(C));x++)for(let y=-Math.floor(Math.sqrt(C));y<=Math.floor(Math.sqrt(C));y++)for(let z=-Math.floor(Math.sqrt(C));z<=Math.floor(Math.sqrt(C));z++)if(x*x+y*y+z*z===n)k.push([x,y,z]);
 const ids=new Map(k.map((x,i)=>[x.join(),i])),F=[0,1,2,3,4,5,6],norm=k.map(x=>x.reduce((s,v)=>s+v*v,0)),comb=(xs,n)=>{let out=[];function rec(i,a){if(a.length===n){out.push(a);return}for(;i<=xs.length-(n-a.length);i++)rec(i+1,[...a,xs[i]])}rec(0,[]);return out},sum=a=>a.reduce((s,i)=>s.map((v,j)=>v+k[i][j]),[0,0,0]).join(),all=[F];let ext=Array.from({length:k.length-7},(_,i)=>i+7);
 for(let m=2;m<=(triples?3:2);m++){const buckets=new Map;for(const a of comb(ext,m)){let key=sum(a);if(!buckets.has(key))buckets.set(key,[]);buckets.get(key).push(a)}for(const h of comb(F,m))for(const a of buckets.get(sum(h))||[])all.push([...F.filter(i=>!h.includes(i)),...a]);}
 const trans=[q=>[-q[0],q[1],q[2]],q=>[q[1],q[0],q[2]],q=>[q[0],q[2],q[1]]].map(f=>k.map(q=>ids.get(f(q).join())));
 const inv=k.map(q=>ids.get(q.map(x=>-x).join()));
 function act(a,P){const raw=a.map(i=>P[i]),ordered=[...raw].sort((a,b)=>a-b);let sg=1;for(let i=0;i<raw.length;i++)for(let j=i+1;j<raw.length;j++)if(raw[i]>raw[j])sg=-sg;return {a:ordered,sg}}
 let allSet=new Set(all.map(a=>a.join())),seen=new Set,orbits=[],nulls=0,badcount=0;
 for(const seed of all){if(seen.has(seed.join()))continue;let q=[{a:seed,sg:1}],o=new Map([[seed.join(),q[0]]]),bad=false;for(let j=0;j<q.length;j++)for(let P of trans){let t=act(q[j].a,P);t.sg*=q[j].sg*act(F,P).sg;let key=t.a.join();if(!allSet.has(key))throw Error("closure");if(o.has(key)){if(o.get(key).sg!==t.sg)bad=true}else {o.set(key,t);q.push(t)}}
 for(let i of o.keys())seen.add(i);if(bad){nulls+=o.size;badcount++;continue}
 let rep=act(seed,inv).a.join();if(!o.has(rep))throw Error("inv");orbits.push({rep,seed:seed.join(),members:q});
 } if(seen.size!==all.length)throw Error("duplicates");
 return {C,k,orbits,nulls,badcount,total:all.length,norm,F}
}
function altMat(k,orbits){
 const Q=(a,b)=>k[a].reduce((s,v,i)=>s+(v-k[b][i])**2,0),norm=k.map(a=>a.reduce((s,v)=>s+v*v,0)),bits=k.map((_,i)=>1n<<BigInt(i)),D=orbits.length,W=orbits.map(o=>o.members.length),T=orbits.map(o=>o.members[0].a.reduce((s,i)=>s+norm[i],0)*o.members.length),M=Array.from({length:D},()=>Array.from({length:D},()=>({}))),lookup=new Map, buckets=new Map,sk=(a,b)=>k[a].map((x,i)=>x+k[b][i]).join();
 for(let i=0;i<k.length;i++)for(let j=i+1;j<k.length;j++){let key=sk(i,j);if(!buckets.has(key))buckets.set(key,[]);buckets.get(key).push([i,j,bits[i]|bits[j]])}
 for(let i=0;i<D;i++)for(let t of orbits[i].members){let mask=t.a.reduce((s,v)=>s|bits[v],0n);if(lookup.has(mask))throw Error("duplicate");lookup.set(mask,{i,sg:t.sg,a:t.a})}
 let connected=0,all=0,zero=0;
 for(let [mask,a]of lookup){let R=M[a.i][a.i];for(let i=0;i<7;i++)for(let j=i+1;j<7;j++){let u=a.a[i],v=a.a[j],m=Q(u,v);R[m]=(R[m]||0)-1;
 let remain=mask^(bits[u]|bits[v]);for(let [p,q,b]of buckets.get(sk(u,v))){if((remain&b)!==0n||p===u||p===v||q===u||q===v)continue;let to=lookup.get(remain|b);if(!to)continue;all++;let r=Q(p,u),s=Q(q,u);if(r===s){zero++;continue}
 // ordered annihilations a_u then a_v; creations a_q then a_p: parity via spectator counts.
 let exp=i+j-1;for(let z of a.a)if(z!==u&&z!==v){if(z<q)exp++;if(z<p)exp++} // q>p, inserted q adds no lower slot for p
 let sg=(exp%2?-1:1)*a.sg*to.sg,R=M[a.i][to.i];R[r]=(R[r]||0)+sg;R[s]=(R[s]||0)-sg;connected++;
 }}
 }
 for(let i=0;i<D;i++)for(let j=0;j<D;j++){let R=M[i][j];for(let k in R)if(R[k]===0)delete R[k]}
 for(let i=0;i<D;i++)for(let j=0;j<D;j++)if(JSON.stringify(M[i][j])!==JSON.stringify(M[j][i]))throw Error("asymmetry "+i+" "+j);
 return {W,T,M,connected,all,zero,support:lookup.size}
}
function verifySupports(){
 const a=altBuild(6),b=altBuild(14),c=altBuild(6,true),d=altBuild(9,true),sel=JSON.parse(SELECTION),extend=(x,key)=>{let lookup=new Map(x.orbits.map(o=>[o.rep,o])),add=sel[key].map(t=>{let o=lookup.get(t.rep.join());if(!o||o.members.length!==t.count||o.members[0].a.filter(i=>i>=7).length!==3)throw Error("triple");return o}); if(new Set(add.map(o=>o.rep)).size!==add.length)throw Error("repeat");return [...b.orbits,...add]};
 const prefix=(u,v)=>u.k.every((q,i)=>q.join()===v.k[i].join());if(!prefix(c,b)||!prefix(d,b))throw Error("prefix");
 let out=[["6",a.k,a.orbits],["14",b.k,b.orbits],["14tr",b.k,extend(c,"24")],["14tr64",b.k,extend(d,"64")]];
 let census=[a,b,c,d].map(x=>({C:x.C,k:x.k.length,total:x.total,orbits:x.orbits.length,nulls:x.nulls,badcount:x.badcount}));
 return {out,census};
}
function evalAlt(M,q,rs){
 const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};
 const R=(a,b=1n)=>{if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),neg=a=>[-a[0],a[1]],cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],floor=(a,b)=>a>=0n?a/b:(a-b+1n)/b,ceil=(a,b)=>-floor(-a,b);
 function atan(m,n){let v=R(0n);for(let i=0n;i<n;i++)v=add(v,R(i%2n?-1n:1n,(2n*i+1n)*m**(2n*i+1n)));let w=add(v,R(n%2n?-1n:1n,(2n*n+1n)*m**(2n*n+1n)));return cmp(v,w)<0n?[v,w]:[w,v]}
 let [a,b]=atan(5n,55n),[c,d]=atan(239n,25n),pl=add(mul(R(16n),a),mul(R(-4n),d)),ph=add(mul(R(16n),b),mul(R(-4n),c));
 const scale=10n**38n;
 function root(x){let l=0n,h=10n*scale;while(h-l>1n){let m=(h+l)/2n;if(m**3n*x[1]<=x[0]*scale**3n)l=m;else h=m}return[R(l,scale),R(h,scale)]}
 let ll=mul(root(mul(R(28n,3n),pl))[0],R(BigInt(rs))),lh=mul(root(mul(R(28n,3n),ph))[1],R(BigInt(rs)));
 let Z=0n,T=0n,V={},Q=q.map(v=>{if(!Number.isSafeInteger(v))throw Error("q");return BigInt(v)});
 for(let i=0;i<Q.length;i++){Z+=BigInt(M.W[i])*Q[i]**2n;T+=BigInt(M.T[i])*Q[i]**2n;for(let j=0;j<Q.length;j++)for(let [k,v]of Object.entries(M.M[i][j]))V[k]=(V[k]||0n)+BigInt(v)*Q[i]*Q[j]}
 let v=R(0n);for(let [k,x]of Object.entries(V))v=add(v,R(x,BigInt(k)*Z*7n));let kin=R(2n*T,7n*Z),kl=mul(kin,div(mul(pl,pl),mul(lh,lh))),kh=mul(kin,div(mul(ph,ph),mul(ll,ll))),vl=div(v,mul(pl,ll)),vh=div(v,mul(ph,lh));if(cmp(vl,vh)>0n)[vl,vh]=[vh,vl];let lo=add(add(kl,vl),div(R(-2837297480n,2000000000n),ll)),hi=add(add(kh,vh),div(R(-2837297479n,2000000000n),lh));
 return {Z:String(Z),T:String(T),V:Object.fromEntries(Object.entries(V).map(([k,v])=>[k,String(v)])),lo12:String(floor(lo[0]*10n**12n,lo[1])),hi12:String(ceil(hi[0]*10n**12n,hi[1])),lo16:String(floor(lo[0]*10n**16n,lo[1])),hi16:String(ceil(hi[0]*10n**16n,hi[1]))}
}
function checkRows(mats,rows,scaling){
 let ans=[];for(let x of [...rows,...scaling.map(x=>({...x,id:"14tr64",tag:x.from,target:x.to}))]){
 let y=evalAlt(mats[x.id==="HF"?"6":x.id],x.q,x.target);
 if(y.Z!==x.Z||y.T!==x.T||JSON.stringify(y.V)!==JSON.stringify(x.V))throw Error("moments "+x.id+" "+x.tag+" "+x.target+" "+JSON.stringify({y:y.V,x:x.V}));if(BigInt(y.lo12)<BigInt(x.lo)||BigInt(y.hi12)>BigInt(x.hi))throw Error("interval");ans.push({id:x.id,tag:x.tag,target:x.target,mode:x.mode||"original",...y})
 }
 for(let s of scaling){let c=rows.find(x=>x.id==="14tr64"&&x.tag===s.from&&x.target===s.from).q,expected=c.map((v,i)=>v*(s.from===1?(i===0?1:(s.mode==="linear"||i<68?2:4)):(i===0?4:(s.mode==="linear"?2:i<68?2:1)))); // linear from2 may common scale2 rather than4
 let got=s.q;if(expected.some((v,i)=>BigInt(v)*BigInt(got[0])!==BigInt(got[i])*BigInt(expected[0])))throw Error("scale "+s.mode+" "+s.from);
 }
 return ans;
}
function exactRanking(base,C,sel,q){
 const d=altBuild(C,true),k=base[1],orbits=base[2],bits=k.map((_,i)=>1n<<BigInt(i)),mask=a=>a.reduce((s,i)=>s|bits[i],0n),kn=k.map(a=>a.reduce((s,x)=>s+x*x,0)),Q=(a,b)=>k[a].reduce((s,v,i)=>s+(v-k[b][i])**2,0),key=(i,j)=>k[i].map((v,t)=>v+k[j][t]).join();
 const candidates=d.orbits.filter(o=>o.members[0].a.filter(i=>i>=7).length===3),reps=new Map(candidates.map((o,i)=>[mask(o.rep.split(",").map(Number)),i])),sums=candidates.map(()=>({})),bucket=new Map;for(let i=0;i<d.k.length;i++)for(let j=i+1;j<d.k.length;j++){let s=key(i,j);if(!bucket.has(s))bucket.set(s,[]);bucket.get(s).push([i,j,bits[i]|bits[j]])}
 let links=0;for(let I=0;I<orbits.length;I++)for(let t of orbits[I].members){let a=t.a,m=mask(a),z=BigInt(q[I])*BigInt(t.sg);for(let i=0;i<7;i++)for(let j=i+1;j<7;j++){let u=a[i],v=a[j],rem=m^bits[u]^bits[v];for(let [p,r,b]of bucket.get(key(u,v))||[]){if((rem&b)!==0n||p===u||p===v||r===u||r===v)continue;let t=reps.get(rem|b);if(t===undefined)continue;let b1=Q(p,u),b2=Q(r,u);if(b1===b2)continue;let s=i+j-1;for(let x of a)if(x!==u&&x!==v){if(x<r)s++;if(x<p)s++}let vsg=s%2?-z:z;let S=sums[t];S[b1]=(S[b1]||0n)+vsg;S[b2]=(S[b2]||0n)-vsg;links++}}
 }
 const gcd=(a,b)=>{a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a};let D=1n;for(let x of sums)for(let m in x){let u=BigInt(m);D=D/gcd(D,u)*u}
 let ranking=candidates.map((o,i)=>{let R=Object.entries(sums[i]).reduce((s,[m,v])=>s+v*(D/BigInt(m)),0n),delta=o.rep.split(",").map(Number).reduce((s,i)=>s+kn[i],0)-6;return{rep:o.rep,count:o.members.length,num:R*R*BigInt(o.members.length),den:BigInt(delta),R}})
 ranking.sort((a,b)=>{let q=a.num*b.den-b.num*a.den;return q>0n?-1:q<0n?1:a.rep.localeCompare(b.rep)});
 let selected=ranking.slice(0,sel.length);if(selected.some((x,i)=>x.rep!==sel[i].rep.join()||x.count!==sel[i].count))throw Error("proposal rank "+C+" "+JSON.stringify(selected.map(x=>x.rep)));
 return {C,available:candidates.length,links,commonDen:String(D),selected:selected.map(x=>({rep:x.rep,count:x.count,R:String(x.R),num:String(x.num),den:String(x.den)})),next:{rep:ranking[sel.length].rep,num:String(ranking[sel.length].num),den:String(ranking[sel.length].den)}}
}
function literalTest(k,orbits){
 let states=orbits.flatMap(o=>o.members).map(x=>x.a),keys=new Map(states.map(a=>[a.join(),a])),Q=(a,b)=>k[a].reduce((s,v,i)=>s+(v-k[b][i])**2,0),bits=k.map((_,i)=>1n<<BigInt(i)),mask=a=>a.reduce((s,i)=>s|bits[i],0n),lookup=new Map(states.map(a=>[mask(a),a])),parity=x=>{let s=1;while(x){x&=x-1n;s=-s}return s};
 function literal(a,b){let A=mask(a),B=mask(b),out={};for(let u of a)for(let v of a){if(u===v)continue;let mid=A^bits[u]^bits[v];if((mid&B)!==mid)continue;let miss=b.filter(z=>(mid&bits[z])===0n);if(miss.length!==2)throw Error("length");for(let i=0;i<2;i++){let p=miss[i],q=miss[1-i];if(k[u].some((x,t)=>x+k[v][t]!==k[p][t]+k[q][t]))continue;let m=Q(p,u);if(!m)continue;let s=1,M=A;for(let z of [u,v,q,p]){s*=parity(M&(bits[z]-1n));M^=bits[z]}if(M!==B)throw Error("literal");out[m]=(out[m]||0)+s;}}
 for(let m in out){if(out[m]%2)throw Error("odd");out[m]/=2;if(!out[m])delete out[m]}return out}
 function pair(a,b){let A=mask(a),B=mask(b),R={};if(A===B){for(let i=0;i<7;i++)for(let j=i+1;j<7;j++){let m=Q(a[i],a[j]);R[m]=(R[m]||0)-1}return R}let remove=a.filter(i=>!(B&bits[i])),insert=b.filter(i=>!(A&bits[i]));if(remove.length!==2)return R;let [u,v]=remove,[p,q]=insert,m=Q(p,u),n=Q(q,u);if(m===n)return R;let s=a.indexOf(u)+a.indexOf(v)-1;for(let z of a)if(z!==u&&z!==v){if(z<p)s++;if(z<q)s++}let sg=s%2?-1:1;R[m]=sg;R[n]=-sg;return R}
 let count=0,diag=0,off=0,zero=0;for(let a of states.slice(0,24)){for(let b of states){let x=literal(a,b),y=pair(a,b);if(JSON.stringify(x)!==JSON.stringify(y))throw Error("literal mismatch");count++;if(a.join()===b.join())diag++;else if(Object.keys(x).length)off++;else zero++}}
 return {count,diag,off,zero}
}
function groupTest(k){const idx=new Map(k.map((q,i)=>[q.join(),i])),gens=[q=>[-q[0],q[1],q[2]],q=>[q[1],q[0],q[2]],q=>[q[0],q[2],q[1]]].map(f=>k.map(q=>idx.get(f(q).join())));let q=[k.map((_,i)=>i)],seen=new Set([q[0].join()]);for(let i=0;i<q.length;i++)for(let g of gens){let a=q[i].map(j=>g[j]),z=a.join();if(!seen.has(z)){seen.add(z);q.push(a)}}if(q.length!==48)throw Error("group");let chi=P=>{let a=P.slice(0,7),s=1;if(a.some(x=>x>=7)||new Set(a).size!==7)throw Error("F");for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)if(a[i]>a[j])s=-s;return s};for(let P of q)for(let Q of q){let S=P.map(j=>Q[j]);if(!seen.has(S.join())||chi(S)!==chi(P)*chi(Q))throw Error("char")}return {group:48,products:2304,positive:q.filter(x=>chi(x)>0).length,negative:q.filter(x=>chi(x)<0).length}}