
function alternate(donor,orig,fit,author){
 const assert=(x,m)=>{if(!x)throw Error(m)},S=10n**40n,T=10n**12n,F=40000n,D=80000n,oldS=10n**30n;
 const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b);
 let fac=[1n];for(let j=1;j<=66;j++)fac.push(fac.at(-1)*BigInt(j));
 let ec=new Map;
 // Positive Taylor for exp(+x), reciprocal enclosures; no alternating/range-halving.
 function ex(n){if(!n)return [S,S];if(ec.has(n))return ec.get(n);const a=BigInt(n),m=64,b=D;assert(a>0n&&a<b*3n,"arg");
 let s=0n,den=b**BigInt(m)*fac[m];
 for(let j=0;j<=m;j++)s+=a**BigInt(j)*b**BigInt(m-j)*(fac[m]/fac[j]);
 // remainder t_(m+1) * (1-a/(b*(m+2)))^-1
 let rn=a**BigInt(m+1)*BigInt(m+2),rd=den*BigInt(m+1)*(b*BigInt(m+2)-a);
 let v=[floor(S*den*rd,s*rd+rn*den),ceil(S*den,s)];
 assert(v[0]>0n&&v[0]<=v[1]&&v[1]<=S,"exp");ec.set(n,v);return v}
 function add(z,x,w){const [l,h]=ex(x);z[0]+=w*(w>=0n?l:h);z[1]+=w*(w>=0n?h:l)}
 function contains(old,nu){return BigInt(old[0])*S<=nu[0]*oldS&&nu[1]*oldS<=BigInt(old[1])*S}
 function scaleSum(z,w,v){z[0]+=w*(w>=0n?v[0]:v[1]);z[1]+=w*(w>=0n?v[1]:v[0])}
 let out=[];
 for(let r of fit){
 const d=donor.find(x=>x.L===r.L&&x.pass===5),a=author.find(x=>x.L===r.L),L=d.L,N=d.N;assert(N*2===L&&d.boundary===(L===6?"P":"A"),"model");assert(JSON.stringify(r.basis)===JSON.stringify(orig.basis),"donor profile");
 const pop=x=>x.toString(2).replaceAll("0","").length;
 const xs=[];for(let x=0;x<1<<L;x++)if(pop(x)===N)xs.push(x);
 const ix=new Map(xs.map((x,i)=>[x,i])),nn=xs.map(x=>Array.from({length:L},(_,i)=>(x>>i)&1));
 let hops=[],seam=0,adj=xs.map(()=>[]);for(let i=0;i<xs.length;i++)for(let u=0;u<L;u++)for(let step of [-1,1]){let v=(u+step+L)%L;if(!nn[i][u]||nn[i][v])continue;const x=xs[i],y=x^(1<<u)^(1<<v),sign=(-1)**(pop(x&((1<<u)-1))+pop((x^(1<<u))&((1<<v)-1))),twist=(Math.abs(u-v)===L-1&&d.boundary==="A")?-1:1;assert(sign*twist===1,"CAR");if(Math.abs(u-v)===L-1)seam++;hops.push([i,ix.get(y)]);adj[i].push(ix.get(y))}
 assert(hops.length===(L===6?72:320)&&seam===(L===6?12:40),"edges");
 const displacement=(b,i)=>nn[i].map((n,j)=>150+b.a*(2*n-1)+b.b*(2*nn[i][(j+L-1)%L]+2*nn[i][(j+1)%L]-2));
 const dis=r.basis.map(b=>nn.map((_,i)=>displacement(b,i)));
 for(let b of dis)for(let v of b)assert(v.reduce((s,x)=>s+x,0)===150*L,"uniform");
 const dist=(a,b)=>a.reduce((s,x,j)=>s+(x-b[j])**2,0);
 const diag=(a,b,n)=>a.reduce((s,x,j)=>s+x*b[j]-300*n[j]*(x+b[j]),0);
 let eL=null,eU=null;for(let i=0;i<xs.length;i++){let z=-adj[i].reduce((s,j)=>s+BigInt(d.q[j]),0n)*10n**10n,p=BigInt(d.q[i]),l=floor(z,p),u=ceil(z,p);if(eL===null||l<eL)eL=l;if(eU===null||u>eU)eU=u}
 const A=eL*100n-9n*BigInt(L)*T/16n,lower=L===6?-9013141571100n:-11985562034400n;
 let result={L,N,states:xs.length,directed:hops.length,seam,electronic:[eL,eU].map(String),A:String(A),levels:{}};
 // Independent numeric proposal replay: single profile α=.6 β=.1, literal normalized coherent diagonal and hops.
 let dd=nn.map((_,i)=>displacement({a:60,b:10},i)),ed=dd.map((u,i)=>diag(u,u,nn[i])/40000),he=hops.map(([i,j])=>[i,j,Math.exp(-dist(dd[i],dd[j])/80000)]);
 let q=d.q.map(x=>x/1e14);for(let t=0;t<350;t++){let v=q.map((x,i)=>(10-ed[i])*x);for(let [i,j,w] of he)v[i]+=q[j]*w;let m=Math.max(...v);q=v.map(x=>x/m)}
 let maxDiff=Math.max(...q.map((x,i)=>Math.abs(Math.round(x*1e14)-r.opt[i])));assert(maxDiff<=4,"opt replay "+maxDiff);result.optMaxIntegerDiff=maxDiff;
 for(let name of ["nofit","method","fit"]){
  ec.clear();let obj=a[name],opt=name==="nofit"?d.q:r.opt,qs=[d.q,d.p,opt].map(a=>a.map(x=>{assert(Number.isSafeInteger(x)&&x>0,"positive");return BigInt(x)})),coeff=(name==="fit"?r.coeff:orig.coeff).map(BigInt);
  assert(JSON.stringify(obj.coeff)===JSON.stringify(coeff.map(Number)),"coeff "+name);assert(JSON.stringify(obj.basis)===JSON.stringify(orig.basis),"basis rows");
  let G=[0n,0n],H=[0n,0n],all=[],fullG=[],fullH=[];
  for(let u=0;u<9;u++){fullG[u]=[];fullH[u]=[];for(let v=0;v<=u;v++){
    let g=[0n,0n],h=[0n,0n],q=qs[orig.basis[u].k],p=qs[orig.basis[v].k],gs=new Set,hs=new Set;
    for(let i=0;i<xs.length;i++){let ex=dist(dis[u][i],dis[v][i]),w=q[i]*p[i],zz=diag(dis[u][i],dis[v][i],nn[i]);add(g,ex,w);add(h,ex,w*BigInt(zz));gs.add(ex);hs.add(ex)}
    for(let [i,j] of hops){let ex=dist(dis[u][i],dis[v][j]);add(h,ex,-F*q[i]*p[j]);hs.add(ex)}
    let o=obj.rows.find(r=>r.u===u&&r.v===v);assert(contains(o.G,g)&&contains(o.H,h),"matrix enclosure "+L+" "+name+" "+u+","+v);assert(o.Ggroups===gs.size&&o.Hgroups===hs.size,"groups");
    let w=coeff[u]*coeff[v]*(u===v?1n:2n);scaleSum(G,w,g);scaleSum(H,w,h);all.push({u,v,G:g.map(String),H:h.map(String),g:gs.size,h:hs.size});
  }}
  assert(G[0]>0n&&H[1]<0n,"signs");assert(contains(obj.G,G)&&contains(obj.H,H),"combined");let lo=floor(H[0]*T,F*G[0]),hi=ceil(H[1]*T,F*G[1]);assert(String(lo)===obj.E12[0]&&String(hi)===obj.E12[1],"energy "+name+" "+lo+" "+hi);
  assert(String(A)===obj.uniformOnlyFloor1e12&&String(eL)===obj.electronic[0]&&String(eU)===obj.electronic[1],"class");
  let P=1000000n;const cert=k=>{let m=(P-k)*A+k*lower-P*hi,det=4n*m*m-9n*BigInt(L)*k*(P-k)*T*T;return {pass:m>0n&&det>0n,margin:String(m),det:String(det)}};let k=BigInt(obj.probability.k);assert(A>hi&&hi>lower&&k<=P/2n,"order");assert(JSON.stringify(cert(k))===JSON.stringify(obj.probability.pass)&&JSON.stringify(cert(k+1n))===JSON.stringify(obj.probability.next)&&cert(k).pass&&!cert(k+1n).pass,"probability");
  // Stable literal q/coeff Rayleigh numeric consistency, not a proof of optimizer global minimum.
  let totals={G:G.map(String),H:H.map(String),E:[String(lo),String(hi)],prob:String(k),pass:cert(k),next:cert(k+1n),matrices:all,distinctNonzero:ec.size};result.levels[name]=totals;
 }
 out.push(result)
 }return out
}

const fs=require('fs'),crypto=require('crypto');
const read=(p,s)=>{let b=fs.readFileSync(p);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==s)throw Error('Git SHA '+p);return JSON.parse(b)};
if(process.argv.length!==6)throw Error('usage: node alternate.js donor-inputs.json AP16-basis.json fitted.json results.json');
const donor=read(process.argv[2],'15862bf3cc5b0e115199963444cadf6532f845c3'),orig=read(process.argv[3],'e3cb4b6fcfe7e81974ea75d2637f06aae1411e55'),fit=read(process.argv[4],'587d22c928210a3c714792d42f4da386a7b2400a'),author=read(process.argv[5],'36b6429ab7284a3258545b15c08187d6cd7e2751');
console.log(JSON.stringify(alternate(donor,orig,fit,author),null,2));
