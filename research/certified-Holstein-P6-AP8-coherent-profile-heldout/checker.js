
function features(data){const {L,N}=data;
 let masks=[];const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};for(let x=0;x<2**L;x++)if(pop(x)===N)masks.push(x);
 let ix=new Map(masks.map((x,k)=>[x,k])),occ=masks.map(x=>Array.from({length:L},(_,i)=>x>>i&1?1:-1)),w=occ.map(e=>e.map((_,i)=>e[(i+L-1)%L]+e[(i+1)%L])),dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
 let z=occ.map((e,i)=>[dot(e,w[i]),dot(w[i],w[i])]),edges=[];
 for(let i=0;i<masks.length;i++){let x=masks[i];for(let u=0;u<L;u++){let v=(u+1)%L;if(((x>>u)^(x>>v))&1){let j=ix.get(x^(1<<u)^(1<<v));if(i<j)edges.push({i,j,c:[dot(occ[i],occ[j]),dot(occ[i],w[j]),dot(w[i],occ[j]),dot(w[i],w[j])]});}}}
 if(edges.length*2!==masks.reduce((a,x)=>a+Array.from({length:L},(_,i)=>((x>>i)^(x>>((i+1)%L)))&1).reduce((s,v)=>s+v,0),0))throw Error('geometry');
 return {L,N,masks,z,edges,qs:[data.q.map(x=>x/1e14),data.p.map(x=>x/1e14)]}
}
function matrices(f,basis){
 let L=f.L,n=basis.length,G=Array.from({length:n},()=>Array(n).fill(0)),H=G.map(x=>x.slice());
 function nr(a,b,z){return L*a*a+2*a*b*z[0]+b*b*z[1]}
 for(let u=0;u<n;u++)for(let v=0;v<=u;v++){
  let {a,b,k}=basis[u],{a:c,b:d,k:l}=basis[v],q=f.qs[k],p=f.qs[l],g=0,h=0;
  for(let i=0;i<q.length;i++){let z=f.z[i],s=Math.exp(-nr(a-c,b-d,z)/8),weight=q[i]*p[i]*s,diag=-9*L/16+(L*a*c+(a*d+b*c)*z[0]+b*d*z[1])/4-1.5*(L*(a+c)+(b+d)*z[0])/4;g+=weight;h+=weight*diag}
  for(let {i,j,c:cr} of f.edges){let aa=nr(a,b,f.z[i]),cc=nr(c,d,f.z[j]),bb=nr(a,b,f.z[j]),dd=nr(c,d,f.z[i]),cross=a*c*cr[0]+a*d*cr[1]+b*c*cr[2]+b*d*cr[3],cross2=a*c*cr[0]+a*d*cr[2]+b*c*cr[1]+b*d*cr[3];
   h-=q[i]*p[j]*Math.exp(-(aa+cc-2*cross)/8)+q[j]*p[i]*Math.exp(-(bb+dd-2*cross2)/8)
  }
  G[u][v]=G[v][u]=g;H[u][v]=H[v][u]=h
 }
 return {G,H}
}
function eigen(G,H){
 let n=G.length,L=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let s=G[i][j];for(let k=0;k<j;k++)s-=L[i][k]*L[j][k];if(i===j){if(s<1e-10)return null;L[i][j]=Math.sqrt(s)}else L[i][j]=s/L[j][j]}
 const solve=(v)=>{let y=[];for(let i=0;i<n;i++){let s=v[i];for(let j=0;j<i;j++)s-=L[i][j]*y[j];y.push(s/L[i][i])}return y};
 let inv=Array.from({length:n},(_,i)=>solve(Array.from({length:n},(_,j)=>+(i===j))));
 let A=Array.from({length:n},()=>Array(n).fill(0)),W=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let k=0;k<n;k++)for(let l=0;l<n;l++)A[i][j]+=inv[k][i]*H[k][l]*inv[l][j];
 for(let sweep=0;sweep<100*n*n;sweep++){let p=0,q=0,m=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(Math.abs(A[i][j])>m){p=i;q=j;m=Math.abs(A[i][j])}if(m<1e-11)break;
  let a=A[p][p],b=A[q][q],x=A[p][q],theta=Math.atan2(2*x,b-a)/2,c=Math.cos(theta),s=Math.sin(theta);
  for(let k=0;k<n;k++)if(k!==p&&k!==q){let u=A[k][p],v=A[k][q];A[k][p]=A[p][k]=c*u-s*v;A[k][q]=A[q][k]=s*u+c*v}
  A[p][p]=c*c*a-2*c*s*x+s*s*b;A[q][q]=s*s*a+2*c*s*x+c*c*b;A[p][q]=A[q][p]=0;
  for(let k=0;k<n;k++){let u=W[k][p],v=W[k][q];W[k][p]=c*u-s*v;W[k][q]=s*u+c*v}
 }
 let j=0;for(let i=1;i<n;i++)if(A[i][i]<A[j][j])j=i;
 let y=W.map(x=>x[j]),x=Array(n).fill(0);for(let i=n-1;i>=0;i--){let s=y[i];for(let k=i+1;k<n;k++)s-=L[k][i]*x[k];x[i]=s/L[i][i]}
 let Hx=0,Gx=0;for(let i=0;i<n;i++)for(let j=0;j<n;j++){Hx+=x[i]*H[i][j]*x[j];Gx+=x[i]*G[i][j]*x[j]}let m=Math.max(...x.map(Math.abs));return {E:Hx/Gx,x:x.map(v=>v/m),eig:A[j][j]}
}

function exactUpper(data,opt,basis,coeff){
 const length=data.L;const assert=(x,m)=>{if(!x)throw Error(m)},S=10n**30n,T=10n**12n,F=40000n,ED=80000n;
 const floor=(a,b)=>{assert(b>0n,"den");return a>=0n?a/b:-((-a+b-1n)/b)},ceil=(a,b)=>-floor(-a,b);
 const fs=features(data),q=[data.q,data.p,opt].map(v=>v.map(x=>{assert(Number.isSafeInteger(x)&&x>0,"electronic positive");return BigInt(x)}));
 assert(opt.length===fs.masks.length&&basis.length===coeff.length,"shape");
 // Explicit physical hop signs on every oriented bond once both directions.
 const pop=x=>{let p=0;while(x){x&=x-1;p++}return p};let seams=0;
 for(let {i,j} of fs.edges){let x=fs.masks[i],y=fs.masks[j],from=-1,to=-1;for(let n=0;n<length;n++)if((x>>n&1)!==(y>>n&1)){if(x>>n&1)from=n;else to=n}
 let p=(pop(x&((1<<from)-1))+pop((x^(1<<from))&((1<<to)-1)))%2?-1:1,antiper=Math.abs(to-from)===length-1&&data.boundary==='A'?-1:1;assert(p*antiper===1,"CAR");if(Math.abs(to-from)===length-1)seams++;}
 let fact=[1n];for(let i=1;i<=25;i++)fact.push(fact.at(-1)*BigInt(i));
 let ec=new Map;
 function expInterval(n){assert(Number.isSafeInteger(n)&&n>=0,"exponent");if(ec.has(n))return ec.get(n);if(!n)return [S,S];let a=BigInt(n),b=ED,c=0;while(a>b){b*=2n;c++}
  function series(m){let v=0n;for(let j=0;j<=m;j++)v+=(j%2?-1n:1n)*a**BigInt(j)*b**BigInt(m-j)*(fact[m]/fact[j]);return [v,b**BigInt(m)*fact[m]]}
  let [l,ld]=series(25),[u,ud]=series(24),lo=floor(l*S,ld),hi=ceil(u*S,ud);assert(lo>0n&&lo<=hi&&hi<=S,"exp initial");
  for(let j=0;j<c;j++){lo=floor(lo*lo,S);hi=ceil(hi*hi,S)}
  assert(lo>0n&&lo<=hi&&hi<=S,"exp directed");ec.set(n,[lo,hi]);return [lo,hi]
 }
 let n=basis.length,rows=[],allGlo=0n,allGhi=0n,allHlo=0n,allHhi=0n,groups=0,maxExp=0;
 const nr=(a,b,z)=>length*a*a+2*a*b*z[0]+b*b*z[1];
 function interval(map){let lo=0n,hi=0n;for(let [n,v] of map){let [l,h]=expInterval(n);if(v<0n){lo+=v*h;hi+=v*l}else{lo+=v*l;hi+=v*h}}return [lo,hi]}
 function add(m,k,v){assert(k>=0&&Number.isSafeInteger(k),"negative distance");m.set(k,(m.get(k)||0n)+v);maxExp=Math.max(maxExp,k)}
 for(let u=0;u<n;u++)for(let v=0;v<=u;v++){let a=basis[u].a,b=basis[u].b,c=basis[v].a,d=basis[v].b,A=q[basis[u].k],B=q[basis[v].k],gm=new Map,hm=new Map;
  for(let i=0;i<A.length;i++){let z=fs.z[i],w=A[i]*B[i],e=nr(a-c,b-d,z),diag=-22500*length+length*a*c+(a*d+b*c)*z[0]+b*d*z[1]-150*(length*(a+c)+(b+d)*z[0]);add(gm,e,w);add(hm,e,w*BigInt(diag))}
  for(let {i,j,c:cr} of fs.edges){let x=nr(a,b,fs.z[i])+nr(c,d,fs.z[j])-2*(a*c*cr[0]+a*d*cr[1]+b*c*cr[2]+b*d*cr[3]),y=nr(a,b,fs.z[j])+nr(c,d,fs.z[i])-2*(a*c*cr[0]+a*d*cr[2]+b*c*cr[1]+b*d*cr[3]);add(hm,x,-F*A[i]*B[j]);add(hm,y,-F*A[j]*B[i])}
  let g=interval(gm),h=interval(hm);groups+=gm.size+hm.size;rows.push({u,v,G:g.map(String),H:h.map(String),Ggroups:gm.size,Hgroups:hm.size});
  let w=BigInt(coeff[u])*BigInt(coeff[v])*(u===v?1n:2n);
  allGlo+=w*(w>=0n?g[0]:g[1]);allGhi+=w*(w>=0n?g[1]:g[0]);allHlo+=w*(w>=0n?h[0]:h[1]);allHhi+=w*(w>=0n?h[1]:h[0]);
 }
 assert(allGlo>0n&&allHhi<0n,"Rayleigh signs");
 let lo=floor(allHlo*T,F*allGlo),hi=ceil(allHhi*T,F*allGhi);
 // Exact uniform-only floor from actual electronic free stoquastic operator, q Collatz.
 let adj=fs.masks.map(()=>[]);for(let {i,j} of fs.edges){adj[i].push(j);adj[j].push(i)}let eL=null,eU=null;
 for(let i=0;i<q[0].length;i++){let v=-adj[i].reduce((s,j)=>s+q[0][j],0n)*10n**10n,l=floor(v,q[0][i]),r=ceil(v,q[0][i]);eL=eL===null||l<eL?l:eL;eU=eU===null||r>eU?r:eU;}
 let A=eL*100n-9n*BigInt(length)*T/16n,L=(length===6?-90131415711n:-119855620344n)*100n;assert(L<hi&&hi<A,"uniform class");
 // p grid 1e-6. E >= A(1-p)+L*p - 6sqrt(p(1-p)). Exact positive margin squared.
 let P=1000000n;function cert(k){let m=(P-k)*A+k*L-P*hi,delta=4n*m*m-9n*BigInt(length)*k*(P-k)*T*T;return {pass:m>0n&&delta>0n,margin:String(m),det:String(delta)}}
 let a=0n,b=P/2n;while(b-a>1n){let c=(a+b)/2n;if(cert(c).pass)a=c;else b=c}assert(cert(a).pass&&!cert(a+1n).pass,"probability");
 return {basis,coeff,rows,groups,expUnique:ec.size,maxExpNumerator:maxExp,expDenominator:String(ED),scale:String(S),G:[String(allGlo),String(allGhi)],H:[String(allHlo),String(allHhi)],Hden:String(F),E12:[String(lo),String(hi)],states:q[0].length,edges:fs.edges.length,seamUndirected:seams,electronic:[String(eL),String(eU)],uniformOnlyFloor1e12:String(A),probability:{k:String(a),unit:"1000000",pass:cert(a),next:cert(a+1n)}};
}

const fs=require('fs'),crypto=require('crypto');
function read(p,sha){let b=fs.readFileSync(p);if(sha&&crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==sha)throw Error("Git SHA");return JSON.parse(b)}
if(process.argv.length!==5)throw Error("usage node checker.js donor-inputs.json AP16-basis.json fitted.json");
let input=read(process.argv[2],"15862bf3cc5b0e115199963444cadf6532f845c3"),orig=read(process.argv[3],"e3cb4b6fcfe7e81974ea75d2637f06aae1411e55"),proposals=read(process.argv[4]),out=[];
for(let r of proposals){let d=input.find(x=>x.L===r.L&&x.pass===5);if(!d||d.N!==d.L/2||d.boundary!==(d.L===6?'P':'A'))throw Error("scope");
 if(JSON.stringify(r.basis)!==JSON.stringify(orig.basis))throw Error("fixed profile transfer");out.push({L:d.L,N:d.N,nofit:exactUpper(d,d.q,r.basis,orig.coeff),method:exactUpper(d,r.opt,r.basis,orig.coeff),fit:exactUpper(d,r.opt,r.basis,r.coeff)})}
console.log(JSON.stringify(out,null,2));
