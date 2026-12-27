const pkey=v=>v.join(","),norm=v=>v.reduce((q,x)=>q+x*x,0),add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]),cmparr=(a,b)=>{for(let i=0;i<a.length;i++)if(a[i]!==b[i])return a[i]-b[i];return 0};
const hf=[],n2=[];for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++)for(let z=-1;z<=1;z++){let v=[x,y,z],n=norm(v);if(n<=1)hf.push(v);else if(n===2)n2.push(v)}
const sectors=new Map,all=[];for(let s=0;s<2;s++)for(let p of hf.filter(v=>norm(v)===1))for(let q of n2){let o=[hf.slice(),hf.slice()];o[s]=hf.filter(v=>pkey(v)!==pkey(p)).concat([q]);let key=pkey(sub(q,p));if(!sectors.has(key))sectors.set(key,[]);sectors.get(key).push(o);all.push(o)}
if(all.length!==144||sectors.size!==38)throw Error("K13 census");
let types={};for(let [k,v] of sectors){let a=k.split(",").map(Number).map(Math.abs).sort((a,b)=>b-a).join(",");types[a]=(types[a]||0)+1;if(v.length!==({"2,1,0":2,"1,1,1":6,"1,0,0":8}[a]))throw Error("symmetry dims")}
const detkey=o=>o.map(v=>v.map(pkey).sort().join(";")).join("|"),sets=new Map([...sectors].map(([k,v])=>[k,new Set(v.map(detkey))]));
const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];let maps=0;for(let perm of perms)for(let e=0;e<8;e++){const f=v=>perm.map((i,k)=>((e>>k)&1?-1:1)*v[i]);for(let [k,ds] of sectors){let target=sets.get(pkey(f(k.split(",").map(Number))));for(let o of ds){if(!target.has(detkey(o.map(s=>s.map(f)))))throw Error("cubic orbit mismatch");maps++}}}
console.log({census:{parents:all.length,sectors:sectors.size,types,maps}});
const S=10n**12n,P=10n**6n,T=S*P,F=(a,b)=>a/b-(a<0n&&a%b?1n:0n),C=(a,b)=>a/b+(a>0n&&a%b?1n:0n),abs=a=>a<0n?-a:a,k=2043330748510n,a=1225998449106n,b=-2010015000000n,E=15031373793293n,vl=102412882990n,vu=102412882991n,self=-6390095916204n,dK=K=>a*BigInt(K)+b-E;
if(dK(14)<=0||dK(15)<=0)throw Error("Q guard");
function tail(R){let x=0n;for(let m=BigInt(R);m<=64n;m++){let den=dK(13n+2n*m*m-6n*m);if(den<=0)throw Error("tail denominator");x+=C(91n*vu*vu*(24n*m*m+2n)*P,m**4n*den)}if(2n*dK(13n+2n*65n**2n-6n*65n)<a*65n**2n)throw Error("tail asymptote");return x+C(91n*vu*vu*52n*P,3n*a*64n**3n)}
function one(R,sh){
 const B=2*R+1,N=B**3,coords=[],spin=[],nn=[];for(let s=0;s<2;s++)for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let z=-R;z<=R;z++){coords.push([x,y,z]);spin.push(s);nn.push(x*x+y*y+z*z)}
 const enc=(p,s)=>s*N+(p[0]+R)*B*B+(p[1]+R)*B+p[2]+R;
 let parents=sectors.get(sh).map(o=>o.flatMap((v,s)=>v.map(p=>enc(p,s))).sort((a,b)=>a-b)).sort(cmparr).map(p=>p.slice().reverse());
 const key=d=>String.fromCharCode(...d),pmap=new Map(parents.map((p,i)=>[key(p),i])),n=parents.length,hm=Array.from({length:n},()=>Array(n).fill(null)),diag=[],glo=Array.from({length:n},()=>Array(n).fill(0n)),ghi=Array.from({length:n},()=>Array(n).fill(0n)),children=new Map;
 let oriented=0,inner=0,links=0,maxDis=0;
 function rem(arr,id){let i=arr.indexOf(id);if(i<0)throw Error("missing ann");arr.splice(i,1);return i%2?-1:1}
 function ins(arr,id){let i=0;while(i<arr.length&&arr[i]>id)i++;if(arr[i]===id)throw Error("occupied create");arr.splice(i,0,id);return i%2?-1:1}
 for(let ix=0;ix<n;ix++){
  let p=parents[ix],occ=new Set(p),col=new Map,dd=13n*k*P+self*P;
  if(p.length!==14||p.reduce((z,i)=>z+nn[i],0)!==13||p.reduce((z,i)=>add(z,coords[i]),[0,0,0]).join(",")!==sh)throw Error("parent");
  for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++){
   let u=p[i],v=p[j],pu=coords[u],pv=coords[v],su=spin[u],sv=spin[v],dist=norm(sub(pu,pv));maxDis=Math.max(maxDis,dist);if(su===sv){if(!dist)throw Error("same orbital");dd-=C(vu*P,BigInt(dist))}
   let sum=add(pu,pv),base=p.slice(),sign0=rem(base,u)*rem(base,v);
   for(let c=su*N;c<(su+1)*N;c++){
    if(occ.has(c))continue;
    let t=coords[c],w=sub(sum,t);if(w.some(x=>Math.abs(x)>R))continue;let e=enc(w,sv);if(c===e||occ.has(e))continue;
    let d=norm(sub(t,pu));if(!d)throw Error("zero transfer");
    let child=base.slice(),sig=sign0*ins(child,e)*ins(child,c),code=key(child),K=13-nn[u]-nn[v]+nn[c]+nn[e];let prev=col.get(code);oriented++;
    if(prev){if(prev.K!==K)throw Error("child K");prev.num=prev.num*d+sig*prev.den;prev.den*=d;prev.count++;if(prev.count>2)throw Error("oriented multiplicity")}
    else col.set(code,{K,num:sig,den:d,count:1})
   }
  }
  diag.push(dd);
  for(let [code,v] of col){if(!v.num)continue;let j=pmap.get(code);if(j!==undefined){if(j===ix)throw Error("diag from substitution");hm[ix][j]=[v.num,v.den];inner++;continue}if(v.K<15||v.K%2!==1)throw Error("odd complement");let ch=children.get(code);if(!ch){ch={K:v.K,entries:[]};children.set(code,ch)}if(ch.K!==v.K)throw Error("child collision");ch.entries.push([ix,v.num,v.den]);links++;}
 }
 if(maxDis>8)throw Error("tail parent size");
 for(let v of children.values()){let den=dK(v.K);if(den<=0n)throw Error("den");for(let [i,x,u] of v.entries)for(let [j,y,w] of v.entries){let numer=vu*vu*BigInt(x)*BigInt(y)*P,q=den*BigInt(u)*BigInt(w);glo[i][j]+=F(numer,q);ghi[i][j]+=C(numer,q)}}
 const t=BigInt(n)*tail(R),dl=[],gersh=[],Hlo=[],Hhi=[],mat=Array.from({length:n},()=>Array(n).fill(0n));
 for(let i=0;i<n;i++){let d=diag[i]-E*P-ghi[i][i]-t;dl.push(d);Hlo.push([]);Hhi.push([]);let row=d;for(let j=0;j<n;j++){if(i===j){Hlo[i].push(0n);Hhi[i].push(0n);continue}
  let [x,u]=hm[i][j]||[0,1],[y,w]=hm[j][i]||[0,1];if(x*w!==y*u)throw Error("hermitian");let xx=BigInt(x),uu=BigInt(u),lo=F(xx*(x<0?vu:vl)*P,uu),hi=C(xx*(x<0?vl:vu)*P,uu);Hlo[i].push(lo);Hhi[i].push(hi);let l=lo-ghi[i][j],h=hi-glo[i][j];row-=abs(l)>abs(h)?abs(l):abs(h);let m=F(l+h,2n),rad=abs(l-m)>abs(h-m)?abs(l-m):abs(h-m);mat[i][j]=m;d-=rad;
 }gersh.push(row);mat[i][i]=d;}
 const ref=auth.find(x=>x.R===R).results.find(x=>x.sh===sh);
 if(links!==ref.links||children.size!==ref.children||inner!==ref.inner||n!==ref.dim)throw Error("author census mismatch");
 let contain=0;for(let i=0;i<n;i++){if(diag[i]<BigInt(ref.diag[i])*P||t>BigInt(ref.tail)*P)throw Error("diag or tail mismatch");for(let j=0;j<n;j++){
 if(glo[i][j]<BigInt(ref.glo[i][j])*P||ghi[i][j]>BigInt(ref.ghi[i][j])*P||Hlo[i][j]<BigInt(ref.hlo[i][j])*P||Hhi[i][j]>BigInt(ref.hhi[i][j])*P)throw Error("interval containment "+i+","+j);
 contain++;}}
 if(R===5&&gersh.some(d=>d<=0n))throw Error("R5 positivity");if(R===4&&(gersh.every(d=>d>0n)!==ref.pass))throw Error("R4 control");
 let prev=1n,M=mat.map(r=>r.slice()),pivots=[];for(let k=0;k<n;k++){let x=M[k][k];pivots.push(String(x));if(x<=0n)break;for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++){let p=x*M[i][j]-M[i][k]*M[k][j];if(p%prev)throw Error("noninteger Bareiss");M[i][j]=p/prev;}prev=x;}
 return {R,sh,n,links,children:children.size,oriented,inner,maxDis,contain,tail:String(t),gersh:gersh.map(String),diagLower:dl.map(String),pivots,pass:gersh.every(x=>x>0n)};
}
let out=[];for(let R of [4,5])for(let sh of ["2,1,0","1,1,1","1,0,0"]){let q=one(R,sh);out.push(q);console.log(q)}