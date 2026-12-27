function kitaevSetup(kind){
 const n=12,mod=(x,m)=>(x%m+m)%m,key=(x,y)=>kind==="rect"?mod(x,3)+","+mod(y,4):mod(4*x+2*y,12)+","+mod(-2*x+2*y,12),cells=[],idx=new Map;
 for(let y=0;y<12;y++)for(let x=0;x<12;x++){let k=key(x,y);if(!idx.has(k)){idx.set(k,cells.length);cells.push([x,y])}}if(cells.length!==12)throw Error("cell quotient");
 const site=(x,y)=>idx.get(key(x,y)),edges=[],pair=new Map;
 for(let i=0;i<n;i++){let [x,y]=cells[i];for(let [col,dx,dy]of [[0,-1,0],[1,0,-1],[2,0,0]]){let j=site(x+dx,y+dy);let e={i,j,col,a:i,b:n+j,id:edges.length};if(pair.has(i+":"+j))throw Error("duplicate edge");pair.set(i+":"+j,e.id);edges.push(e)}}
 let adj=Array.from({length:2*n},()=>[]);for(let e of edges){adj[e.a].push(e);adj[e.b].push(e)}let seen=new Set([0]),q=[0],tree=new Set;for(let k=0;k<q.length;k++)for(let e of adj[q[k]]){let v=e.a===q[k]?e.b:e.a;if(!seen.has(v)){seen.add(v);q.push(v);tree.add(e.id)}}if(tree.size!==23)throw Error("tree");let chords=edges.filter(e=>!tree.has(e.id));if(chords.length!==13)throw Error("cycle rank");
 // physical global projection sign: gauge Majorana pairs then matter pairs, local site order A all then B all.
 let perm=[];for(let e of edges)perm.push(4*e.a+e.col,4*e.b+e.col);for(let i=0;i<n;i++)perm.push(4*i+3,4*(n+i)+3);if(new Set(perm).size!==4*2*n)throw Error("Majorana permutation");
 let inv=0;for(let i=0;i<perm.length;i++)for(let j=0;j<i;j++)if(perm[j]>perm[i])inv++;let geomSign=inv%2?-1:1;
 let loops=[];for(let [x,y]of cells){let a=site(x,y),b=site(x,y),c=site(x+1,y),d=site(x+1,y-1),e=site(x+1,y-1),f=site(x,y-1);let l=[pair.get(a+":"+b),pair.get(c+":"+b),pair.get(c+":"+d),pair.get(e+":"+d),pair.get(e+":"+f),pair.get(a+":"+f)];if(l.some(i=>i===undefined)||new Set(l).size!==6)throw Error("face");loops.push(l)}
 let edgeCount=Array(36).fill(0);for(let l of loops)for(let e of l)edgeCount[e]++;if(edgeCount.some(x=>x!==2))throw Error("face incidence");
 return{kind,n,cells,edges,tree:[...tree],chords:chords.map(e=>e.id),geomSign,inv,loops}
}
function gaugeSweep(s){
 let n=s.n,groups=new Map,polyGroups=new Map,allFlux=0,zeroFlux=[],safe=x=>{if(!Number.isSafeInteger(x))throw Error("integer overflow");return x};
 function det(B){let a=B.map(x=>x.slice()),p=1,sg=1;for(let i=0;i<n-1;i++){let j=i;while(j<n&&a[j][i]===0)j++;if(j===n)return 0;if(j!==i){[a[i],a[j]]=[a[j],a[i]];sg=-sg}let v=a[i][i];for(let k=i+1;k<n;k++)for(let l=i+1;l<n;l++){let z=safe(safe(a[k][l]*v)-safe(a[k][i]*a[i][l]));if(z%p)throw Error("det division");a[k][l]=z/p}p=v}return sg*a[n-1][n-1]}
 function polynomial(A){let P=A.map(r=>r.slice()),tr=[];for(let k=1;k<=n;k++){tr.push(BigInt(P.reduce((a,r,i)=>safe(a+r[i]),0)));if(k<n){let Q=Array.from({length:n},()=>Array(n).fill(0));for(let i=0;i<n;i++)for(let j=0;j<n;j++){let z=0;for(let l=0;l<n;l++)z=safe(z+safe(P[i][l]*A[l][j]));Q[i][j]=z}P=Q}}
 let c=[1n];for(let k=1;k<=n;k++){let a=0n;for(let i=1;i<=k;i++)a+=c[k-i]*tr[i-1];if(a%BigInt(k))throw Error("Newton division");c.push(-a/BigInt(k))}return c}
 for(let mask=0;mask<8192;mask++){let u=Array(36).fill(1),prod=1;for(let i=0;i<13;i++)if(mask>>i&1){u[s.chords[i]]=-1;prod=-prod}let B=Array.from({length:n},()=>Array(n).fill(0));for(let e of s.edges)B[e.i][e.j]=u[e.id];let A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>B.reduce((a,r)=>a+r[i]*r[j],0))),p=polynomial(A),d=det(B);if(p[n]!==BigInt(d)**2n)throw Error("det^2");
 let parity=d===0?2:s.geomSign*prod*Math.sign(d),key=p.join(",");if(!polyGroups.has(key))polyGroups.set(key,p.map(String));
 let gkey=key+"|"+parity,g=groups.get(gkey)||{poly:p.map(String),parity,classes:[]};let flux=0;for(let i=0;i<s.loops.length;i++)if(s.loops[i].reduce((a,k)=>a*u[k],1)<0)flux|=1<<i;if(flux===0)zeroFlux.push(mask);else allFlux++;
 g.classes.push({mask,flux,det:d});groups.set(gkey,g)}
 if(zeroFlux.length!==4||allFlux!==8188)throw Error("Wilson count");return{groups:[...groups.values()],polyCount:polyGroups.size,zeroFlux,allFlux}
}


function isolate(s,g){
const n=s.n,D=10n**10n,S=10n**10n,abs=x=>x<0n?-x:x,fl=(a,b)=>a/b-(a<0n&&a%b?1n:0n),ce=(a,b)=>-fl(-a,b),gcd=(a,b)=>{a=abs(a);while(b)[a,b]=[b,a%b];return a};
function eig(mask){let u=Array(36).fill(1);for(let i=0;i<13;i++)if(mask>>i&1)u[s.chords[i]]=-1;let B=Array.from({length:n},()=>Array(n).fill(0));for(let e of s.edges)B[e.i][e.j]=u[e.id];let A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>B.reduce((a,r)=>a+r[i]*r[j],0)));
 for(let sweep=0;sweep<60;sweep++){let mx=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let a=A[i][j];mx=Math.max(mx,Math.abs(a));if(Math.abs(a)<1e-14)continue;let tau=(A[j][j]-A[i][i])/(2*a),t=Math.sign(tau||1)/(Math.abs(tau)+Math.hypot(1,tau)),c=1/Math.sqrt(1+t*t),sn=t*c;A[i][i]-=t*a;A[j][j]+=t*a;A[i][j]=A[j][i]=0;for(let h=0;h<n;h++)if(h!==i&&h!==j){let x=A[h][i],y=A[h][j];A[h][i]=A[i][h]=c*x-sn*y;A[h][j]=A[j][h]=sn*x+c*y}}if(mx<1e-12)break}return A.map((r,i)=>r[i]).sort((a,b)=>a-b)}
function trim(p){while(p.length&&p.at(-1)===0n)p.pop();return p}
function prim(p){trim(p);let g=p.reduce(gcd,0n);if(g>1n)p=p.map(x=>x/g);if(p.length&&p.at(-1)<0n)p=p.map(x=>-x);return p}
function rem(a,b){a=a.slice();while(a.length>=b.length){let v=a.at(-1),w=b.at(-1),d=a.length-b.length;a=a.map(z=>z*w);for(let i=0;i<b.length;i++)a[d+i]-=v*b[i];a=prim(a)}return a}
function squareFree(c){let p=c.slice().reverse(),d=p.slice(1).map((x,i)=>x*BigInt(i+1)),a=prim(p.slice()),b=prim(d);while(b.length){let r=rem(a,b);a=b;b=r}let q=Array(p.length-a.length+1).fill(0n),r=p.slice();for(let i=q.length-1;i>=0;i--){let v=r[i+a.length-1];if(v%a.at(-1))throw Error("squarefree exact division");q[i]=v/a.at(-1);for(let j=0;j<a.length;j++)r[i+j]-=q[i]*a[j]}if(r.some(x=>x!==0n))throw Error("squarefree remainder");return q.reverse()}
function count(c,m){let q=[c[0]],power=1n;for(let k=1;k<c.length;k++){power*=D;let r=Array(q.length+1).fill(0n);for(let j=0;j<q.length;j++){r[j]+=m*q[j];r[j+1]+=q[j]}r[0]+=c[k]*power;q=r}let z=0;while(z<q.length&&q[z]===0n)z++;let var0=0,sign=0;for(let j=q.length-1;j>=z;j--){let t=q[j]>0n?1:q[j]<0n?-1:0;if(t){if(sign&&sign!==t)var0++;sign=t}}return{lt:c.length-1-var0-z,le:c.length-1-var0,zero:z,gt:var0}}
function root(n){if(n<0n)throw Error("sqrt");let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(b-a>1n){let m=(a+b)/2n;if(m*m<=n)a=m;else b=m}return a}
let cache=new Map,checks=0,groups=[];
for(let G of g.groups){let key=G.poly.join(","),r=cache.get(key);if(!r){let c=G.poly.map(BigInt),sf=squareFree(c),en=eig(G.classes[0].mask),nullity=count(c,0n).zero,boxes=[];
 for(let k=0;k<n;k++){if(k<nullity){boxes.push([0n,0n]);continue}let a=BigInt(Math.max(0,Math.floor(en[k]*Number(D))-1)),b=BigInt(Math.ceil(en[k]*Number(D))+1),ca=count(c,a),cb=count(c,b);checks+=2;let step=2n;while(ca.lt>k){a=a>step?a-step:0n;ca=count(c,a);step*=2n;checks++}step=2n;while(cb.le<=k){b+=step;cb=count(c,b);step*=2n;checks++}if(ca.lt>k||cb.le<=k)throw Error("root bracket");if(ca.zero&&ca.lt<=k&&ca.le>k)b=a;else if(cb.zero&&cb.lt<=k&&cb.le>k)a=b;boxes.push([a,b])}
 // merge overlapping certified intervals and verify exactly one distinct root per cluster; all repeated roots prove equality.
 let cl=[];for(let [a,b] of boxes){let t=cl.at(-1);if(t&&a<=t.hi){t.hi=b>t.hi?b:t.hi;t.lo=a<t.lo?a:t.lo;t.mult++}else cl.push({lo:a,hi:b,mult:1})};let rank=0;for(let t of cl){let a=count(sf,t.lo),b=count(sf,t.hi),ca=count(c,t.lo),cb=count(c,t.hi);checks+=4;if(b.le-a.lt!==1||cb.le-ca.lt!==t.mult||ca.lt!==rank)throw Error("cluster distinct/multiplicity "+JSON.stringify([en,t.mult,a,b,ca,cb]));rank+=t.mult;let l=root(fl(t.lo*S*S,D)),u0=ce(t.hi*S*S,D),u=root(u0);if(u*u<u0)u++;t.slo=l;t.shi=u}if(rank!==n)throw Error("rank");r={sf:sf.map(String),nullity,clusters:cl.map(t=>Object.fromEntries(Object.entries(t).map(([k,v])=>[k,String(v)])))};cache.set(key,r)}
 groups.push({...G,...r})}
 return{groups,checks,polyCount:cache.size,scale:String(S),eigenScale:String(D)}
}


function spectrum(g){
const n=12,abs=x=>x<0n?-x:x,bin=(n,k)=>{let z=1;for(let j=1;j<=k;j++)z=z*(n-j+1)/j;return BigInt(z)},levels=[],groups=[];let dim=0n;
for(let [gi,G]of g.groups.entries()){let C=G.clusters.map(x=>({lo:BigInt(x.slo),hi:BigInt(x.shi),m:Number(x.mult),zero:BigInt(x.shi)===0n})),level=new Map,ng=0n;
 function rec(i,par,lo,hi,m,k){if(i===C.length){if((G.parity===-1?1:0)!==par)return;ng+=m;let sig=k.join(","),old=level.get(sig);if(old){if(old.lo!==lo||old.hi!==hi)throw Error("zero signature");old.deg+=m}else level.set(sig,{sig,lo,hi,deg:m});return}let a=C[i];for(let j=0;j<=a.m;j++){let z=BigInt(2*j-a.m),l=z*(z<0n?a.hi:a.lo),u=z*(z<0n?a.lo:a.hi);rec(i+1,par^(j&1),lo+l,hi+u,m*bin(a.m,j),a.zero?k:k.concat(j))}}
 rec(0,0,0n,0n,1n,[]);if(ng!==2048n)throw Error("physical dimension "+gi+" "+ng);dim+=ng*BigInt(G.classes.length);
 let L=[...level.values()].sort((a,b)=>a.lo<b.lo?-1:a.lo>b.lo?1:a.hi<b.hi?-1:a.hi>b.hi?1:0),firstOmit=L.length>16?L[16].lo:null;groups.push({gi,classes:G.classes.length,levels:L.length,firstOmit:firstOmit===null?null:String(firstOmit)});
 for(let x of L.slice(0,16))levels.push({...x,gi,deg:x.deg*BigInt(G.classes.length)})
}
if(dim!==2n**24n)throw Error("physical total");
function select(pool){let minU=pool.reduce((a,b)=>a<b.hi?a:b.hi,pool[0].hi),c=pool.filter(x=>x.lo<=minU),minL=c.reduce((a,b)=>a<b.lo?a:b.lo,c[0].lo);return{minL,minU,c}}
let q0=select(levels),gIDs=new Set(q0.c.map(x=>x.gi+"|"+x.sig));let q1=select(levels.filter(x=>!gIDs.has(x.gi+"|"+x.sig))),g1IDs=new Set(q1.c.map(x=>x.gi+"|"+x.sig)),q2=select(levels.filter(x=>!gIDs.has(x.gi+"|"+x.sig)&&!g1IDs.has(x.gi+"|"+x.sig)));
let omitted=groups.map(x=>x.firstOmit===null?null:BigInt(x.firstOmit)).filter(x=>x!==null).reduce((a,b)=>a<b?a:b,100n*BigInt(g.scale));
if(omitted<=q2.minU)throw Error("omitted candidates");
function show(x){return{lo:String(x.minL),hi:String(x.minU),c:x.c.map(a=>({...a,lo:String(a.lo),hi:String(a.hi),deg:String(a.deg),parity:g.groups[a.gi].parity,classes:g.groups[a.gi].classes,clusters:g.groups[a.gi].clusters}))}}
return{dimension:String(dim),groupCount:g.groups.length,omittedLower:String(omitted),ground:show(q0),first:show(q1),second:show(q2),groups,retainedLevels:levels.length}
}

function verifyClifford(s){
 const n=s.n,edges=s.edges,phase=(a,b)=>{let x=a,sign=0;while(x){let z=x&-x;let t=b&(z-1n);while(t){t&=t-1n;sign^=1}x^=z}return 2*sign},mul=(a,b)=>({m:a.m^b.m,p:(a.p+b.p+phase(a.m,b.m))&3}),one={m:0n,p:0},mon=(idx,p=0)=>idx.reduce((z,i)=>mul(z,{m:1n<<BigInt(i),p:0}),{m:0n,p}),prod=xs=>xs.reduce(mul,one),eq=(a,b)=>a.m===b.m&&a.p===b.p,siteD=i=>mon([4*i,4*i+1,4*i+2,4*i+3]),sigma=(i,c)=>mon([4*i+c,4*i+3],1),u=e=>mon([4*e.a+e.col,4*e.b+e.col],1),matter=i=>mon([4*i+3,4*(n+i)+3],1);
 let global=prod(Array.from({length:2*n},(_,i)=>siteD(i))),rhs=prod([...edges.map(u),...Array.from({length:n},(_,i)=>matter(i))]);rhs.p=(rhs.p+(s.geomSign<0?2:0))&3;if(!eq(global,rhs))throw Error("global D parity sign");
 for(let e of edges){let l=mul(sigma(e.a,e.col),sigma(e.b,e.col)),r=mul(u(e),mon([4*e.a+3,4*e.b+3],1));r.p=(r.p+2)&3;if(!eq(l,r))throw Error("bond sign")}
 let faces=[];for(let ids of s.loops){let siteColors=new Map;for(let i of ids){let e=edges[i];for(let site of [e.a,e.b]){let a=siteColors.get(site)||[];a.push(e.col);siteColors.set(site,a)}}if(siteColors.size!==6)throw Error("face vertices");let W=prod([...siteColors].sort((a,b)=>a[0]-b[0]).map(([i,c])=>sigma(i,3-c[0]-c[1]))),D=prod([...siteColors.keys()].sort((a,b)=>a-b).map(siteD)),rhs=prod(ids.map(i=>u(edges[i])));if(!eq(mul(W,D),rhs))throw Error("plaquette Clifford sign");faces.push({ids,vertices:[...siteColors.keys()].sort((a,b)=>a-b)})}
 const mod=(x,m)=>(x%m+m)%m,key=(x,y)=>s.kind==="rect"?mod(x,3)+","+mod(y,4):mod(4*x+2*y,12)+","+mod(-2*x+2*y,12),map=new Map(s.cells.map(([x,y],i)=>[key(x,y),i])),pair=new Map(edges.map(e=>[e.i+":"+e.j,e.id])),site=(x,y)=>map.get(key(x,y));
 function path(dx,dy){let x=0,y=0,out=[];for(let i=0;i<Math.abs(dx);i++){let a=site(x,y),b=site(x+Math.sign(dx),y);let z=dx>0?a:b;out.push(pair.get(a+":"+z),pair.get(b+":"+z));x+=Math.sign(dx)}for(let i=0;i<Math.abs(dy);i++){let a=site(x,y),b=site(x,y+Math.sign(dy));let z=dy>0?a:b;out.push(pair.get(a+":"+z),pair.get(b+":"+z));y+=Math.sign(dy)}if(site(x,y)!==site(0,0)||out.some(x=>x===undefined))throw Error("Wilson loop");return out}
 let periods=s.kind==="rect"?[[3,0],[0,4]]:[[2,2],[-2,4]],paths=periods.map(([x,y])=>path(x,y));
 function signs(mask){let u=Array(36).fill(1);for(let i=0;i<13;i++)if(mask>>i&1)u[s.chords[i]]=-1;return paths.map(p=>p.reduce((a,i)=>a*u[i],1))}
 return{globalD:true,bondChecks:36,plaquetteChecks:faces.length,faces,periods,paths,signs}
}

function polyControl(s,g){
const n=12;
function det(M){let A=M.map(r=>r.map(BigInt)),last=1n,sg=1n;for(let i=0;i<n-1;i++){let j=i;while(j<n&&A[j][i]===0n)j++;if(j===n)return 0n;if(j!==i){[A[j],A[i]]=[A[i],A[j]];sg=-sg}let p=A[i][i];for(let a=i+1;a<n;a++)for(let b=i+1;b<n;b++){let z=A[a][b]*p-A[a][i]*A[i][b];if(z%last!==0n)throw Error("integer division");A[a][b]=z/last}last=p}return sg*A[n-1][n-1]}
let checks=0;for(let G of g.groups){let mask=G.classes[0].mask,u=Array(36).fill(1);for(let i=0;i<13;i++)if(mask>>i&1)u[s.chords[i]]=-1;let B=Array.from({length:n},()=>Array(n).fill(0));for(let e of s.edges)B[e.i][e.j]=u[e.id];let A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>B.reduce((z,r)=>z+r[i]*r[j],0))),p=G.poly.map(BigInt);for(let k of [-1,0,1,5,10]){let L=A.map((r,i)=>r.map((v,j)=>(i===j?k:0)-v)),d=det(L),v=p.reduce((z,a)=>z*BigInt(k)+a,0n);if(d!==v)throw Error("poly determinant "+k);checks++}}
return {checks,groups:g.groups.length,points:[-1,0,1,5,10]}
}
// Reproduce: node verify.js rect or node verify.js hex (JSON output). All numerical diagonalization only proposes exact rational brackets.
if(typeof require!=='undefined'&&typeof process!=='undefined'){let kind=process.argv[2];if(!['rect','hex'].includes(kind))throw Error('choose rect or hex');let s=kitaevSetup(kind),g=gaugeSweep(s),iso=isolate(s,g),levels=spectrum(iso),cv=verifyClifford(s),poly=polyControl(s,g);console.log(JSON.stringify({s,iso,levels,clifford:{...cv,signs:undefined,zeroFlux:g.zeroFlux.map(m=>[m,cv.signs(m)]),ground:levels.ground.c[0].classes.map(z=>[z.mask,cv.signs(z.mask)]),first:levels.first.c[0].classes.map(z=>[z.mask,cv.signs(z.mask)])},poly},null,2))}
