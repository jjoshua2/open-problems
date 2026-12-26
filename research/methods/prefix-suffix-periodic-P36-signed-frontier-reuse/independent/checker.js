
function build(R,C,periodR,periodC,anis,power){
 let N=R*C,edge=[],deg=Array(N).fill(0),seen=new Set,coord=i=>[Math.floor(i/C),i%C],delta=(i,j)=>{let [r,c]=coord(i),[s,t]=coord(j),a=Math.abs(r-s),b=Math.abs(c-t);return [periodR?Math.min(a,R-a):a,periodC?Math.min(b,C-b):b]};
 let rats=[[6n,5n],[13n,11n],[21n,20n]].map(z=>z.map(x=>x**BigInt(power)));
 // Independent unordered pair classification using minimum-image distances.
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){let [a,b]=delta(i,j),k=-1;if(a===0&&b===1)k=0;else if(a===1&&b===0)k=anis?1:0;else if(a===1&&b===1)k=2;if(k>=0){edge.push({i,j,k});deg[i]++;deg[j]++}}
 let last=Array.from({length:N},(_,i)=>i),first=Array(N).fill(N),end=Array.from({length:N},()=>[]),incident=Array.from({length:N},()=>[]);
 for(let e of edge){let {i,j}=e;end[j].push(e);last[i]=Math.max(last[i],j);last[j]=Math.max(last[j],j);first[i]=Math.min(first[i],j);first[j]=Math.min(first[j],j);incident[i].push(e);incident[j].push(e)}
 let live=[],steps=[],work=0,peak=0;
 for(let t=0;t<N;t++){
  let inN=2**live.length,ext=live.concat(t),out=ext.filter(i=>last[i]>t),outN=2**out.length;
  let pos=new Map(ext.map((x,j)=>[x,j])),mask=end[t].map(e=>[pos.get(e.i),pos.get(e.j),e.k,e.i,e.j]),proj=new Int32Array(2*inN),w=[],zz=new Int8Array(2*inN);
  for(let v=0;v<2*inN;v++){let dest=0;for(let j=0;j<out.length;j++)if((v>>>pos.get(out[j]))&1)dest|=1<<j;proj[v]=dest;let q=1n,z=0;for(let [a,b,k] of mask){let x=((v>>>a)^(v>>>b))&1;q*=rats[k][x];if(k<2)z+=1-2*x}w.push(q);zz[v]=z}
  steps.push({inN,outN,size:inN*2,proj,w,zz,mask});work+=2*inN;peak=Math.max(peak,ext.length);live=out;
 }
 if(live.length)throw Error("frontier not empty");
 return {R,C,N,edge,first,last,incident,rats,steps,work,peak};
}
function prefix(p,obs=false){
 let F=[[1n]],Z=[0n];
 for(let s of p.steps){let next=Array(s.outN).fill(0n),z=Array(s.outN).fill(0n),f=F.at(-1);
 for(let v=0;v<s.inN;v++){let w0=s.w[v],w1=s.w[v+s.inN],d0=s.proj[v],d1=s.proj[v+s.inN],t0=f[v]*w0,t1=f[v]*w1;next[d0]+=t0;next[d1]+=t1;if(obs){z[d0]+=Z[v]*w0+t0*BigInt(s.zz[v]);z[d1]+=Z[v]*w1+t1*BigInt(s.zz[v+s.inN])}}
 F.push(next);Z=z;
 }return {F,G:Z[0]}
}
function pull(s,b,W=s.w,sign=false){let a=Array(s.inN);for(let v=0;v<s.inN;v++){let u=v+s.inN,l=W[v]*b[s.proj[v]],r=W[u]*b[s.proj[u]];a[v]=sign?l-r:l+r}return a}
function suffix(p){let B=Array(p.N+1);B[p.N]=[1n];for(let t=p.N-1;t>=0;t--)B[t]=pull(p.steps[t],B[t+1]);return B}
const dot=(a,b)=>{if(a.length!==b.length)throw Error("dot shape");return a.reduce((z,q,i)=>z+q*b[i],0n)};
function hole(p,F,B,h){let a=p.first[h],b=p.last[h],v=B[b+1];for(let j=b;j>=a;j--){let s=p.steps[j],q=s.mask.filter(([x,y,k,i,l])=>i!==h&&l!==h);
 let W;if(q.length===s.mask.length)W=s.w;else W=Array.from({length:s.size},(_,x)=>q.reduce((w,[a,b,k])=>w*p.rats[k][((x>>>a)^(x>>>b))&1],1n));
 v=pull(s,v,W)
 }let removed=dot(F[a],v),pq=p.incident[h].reduce((w,{k})=>w*(k===0?30n:k===1?143n:420n),1n);return {removed:String(removed),X:String(removed*pq),a,b,forwardJoin:p.steps[b].outN};
}
function signed(p,F,B,reps){return reps.map(r=>{let mask=BigInt(r.rep),ids=[];for(let i=0;i<p.N;i++)if(mask&(1n<<BigInt(i)))ids.push(i);if(!ids.length)return F.at(-1)[0].toString();let a=ids[0],b=ids.at(-1),v=B[b+1],set=new Set(ids);for(let t=b;t>=a;t--)v=pull(p.steps[t],v,p.steps[t].w,set.has(t));return String(dot(F[a],v))})}
function exact(p){let {F,G}=prefix(p,true),B=suffix(p),D=F.at(-1)[0];if(B[0][0]!==D)throw Error("adjoint");let rows=Array.from({length:p.N},(_,h)=>hole(p,F,B,h)),X=rows.reduce((z,x)=>z+BigInt(x.X),0n),H=-G-3n*X;
 let a=Math.min(...rows.map(x=>x.b+1)),windows=rows.reduce((z,x)=>z+p.steps.slice(x.a,x.b+1).reduce((z,s)=>z+s.size,0),0),back=p.steps.slice(a).reduce((z,s)=>z+s.size,0),joins=rows.reduce((z,x)=>z+x.forwardJoin,0);
 return {D:String(D),G:String(G),X:String(X),H:String(H),rows,counts:[0,1,2].map(k=>p.edge.filter(e=>e.k===k).length),peak:p.peak,work:{full:p.work,forward:p.work,backward:back,windows,joins,prefixSuffix:p.work+back+windows,naive:(1+p.N)*p.work},last:{row:rows.at(-1),backward:0,windows:p.steps.at(-1).size,joins:1,forward:p.work,naive:2*p.work}};
}
function literal(p){let size=2**p.N;if(size>4096)throw Error("literal cap");let f=[],D=0n,G=0n,X=0n,holes=Array(p.N).fill(0n);for(let x=0;x<size;x++){let a=1n,g=0;for(let {i,j,k} of p.edge){let d=((x>>>i)^(x>>>j))&1;a*=k===0?[6n,5n][d]:k===1?[13n,11n][d]:[21n,20n][d];if(k<2)g+=1-2*d}f.push(a);D+=a*a;G+=a*a*BigInt(g)}
 for(let i=0;i<p.N;i++)for(let x=0;x<size;x++){let q=f[x]*f[x^(1<<i)];holes[i]+=q;X+=q}return {D:String(D),G:String(G),X:String(X),H:String(-G-3n*X),holes:holes.map(String)}
}

function mixedPeer(p,archive,rawF,old,now){
 let rep=archive.rep,s=rep.length,N=36,L=6,orbitMap=new Map,orbits=[],sc=1n<<36n;
 const point=(r,c)=>((r+L)%L)*L+(c+L)%L;
 const perm=[(r,c)=>point(r+1,c),(r,c)=>point(r,c+1),(r,c)=>point(c,-r),(r,c)=>point(r,-c)].map(f=>Array.from({length:36},(_,i)=>1n<<BigInt(f(i/6|0,i%6))));
 const bits=Array.from({length:36},(_,i)=>1n<<BigInt(i));
 const transform=(x,t)=>{let y=0n;for(let i=0;i<36;i++)if(x&bits[i])y|=t[i];return y};
 for(let i=0;i<s;i++){let x=BigInt(rep[i].rep),all=[x],seen=new Set(all);for(let a=0;a<all.length;a++)for(let t of perm){let y=transform(all[a],t);if(!seen.has(y)){seen.add(y);all.push(y)}}if(all.length!==rep[i].n)throw Error("orbit count");for(let v of all){if(orbitMap.has(v))throw Error("duplicate orbit");orbitMap.set(v,i)}orbits.push(all);}
 let edges=p.edge.filter(x=>x.k<2).map(x=>bits[x.i]|bits[x.j]),F=rawF.map(BigInt),G=Array.from({length:24},()=>Array(24).fill(0n)),H=Array.from({length:24},()=>Array(24).fill(0n)),transitions=0;
 G[0][0]=BigInt(now.D);H[0][0]=BigInt(now.H);
 for(let a=0;a<23;a++){
 let size=BigInt(orbits[a].length),k=rep[a].k;let count=Array(s).fill(0n);
 for(let m of orbits[a]){if(m.toString(2).replace(/0/g,'').length!==k&&m!==0n)throw Error("popcount");for(let e of edges){let y=m^e,b=orbitMap.get(y);if(b===undefined)throw Error("missing neighbor");count[b]++;transitions++}}
 let d=-3n*BigInt(N-2*k);
 G[0][a+1]=G[a+1][0]=size*F[a];
 H[0][a+1]=H[a+1][0]=size*d*F[a]-count.reduce((z,x,i)=>z+x*F[i],0n);
 G[a+1][a+1]=sc*size;
 for(let b=0;b<23;b++)H[b+1][a+1]=sc*((a===b?size*d:0n)-count[b]);
 }
 let q=old.q.map(BigInt),num=0n,den=0n;for(let i=0;i<24;i++)for(let j=0;j<24;j++){
 if(String(G[i][j])!==old.G[i][j]||String(H[i][j])!==old.H[i][j]||G[i][j]!==G[j][i]||H[i][j]!==H[j][i])throw Error("matrix");
 num+=q[i]*H[i][j]*q[j];den+=q[i]*G[i][j]*q[j]
 }
 if(num!==BigInt(old.num)||den!==BigInt(old.den)||den<=0n)throw Error("quotient");
 return {orbits:s,masks:orbitMap.size,retained:23,matrixEntries:1152,transitions,num:String(num),den:String(den),
 upperTotal1e9:String(num*10n**9n/den),upperSite1e9:String(num*10n**9n/(den*36n)),G:G.map(x=>x.map(String)),H:H.map(x=>x.map(String)),q:q.map(String)}
}

const fs=require('fs');
const [priorControls,priorWalsh,priorMixed,authorActual,authorCylinder,authorWalsh,authorMixed]=process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')));
if(process.argv.length!==9)throw Error("usage: node checker.js old-controls old-Walsh old-mixed author-actual author-cylinder author-Walsh author-mixed");
const p=build(6,6,true,true,false,2),c=build(3,4,false,true,true,2),a=exact(p),b=exact(c),l=literal(c);
const assert=(x,m)=>{if(!x)throw Error(m)};
for(let [m,x] of [[a,authorActual.x],[b,authorCylinder.x]]){for(let j of ["D","G","X","H","peak"])assert(m[j]===x[j],j);for(let i=0;i<m.rows.length;i++){let r=m.rows[i],s=x.rows[i];assert(r.X===s.X&&r.removed===s.removed&&r.a===s.first&&r.b===s.last&&r.forwardJoin===s.join,"hole");}for(let j of Object.keys(m.work))assert(m.work[j]===x.work[j],j);}
let old=priorControls.brute.a6;assert(a.D===old.D&&a.H===old.H&&BigInt(a.G)===12n*BigInt(old.Z)&&BigInt(a.X)===36n*BigInt(old.X),"old");
for(let i=0;i<12;i++)assert(b.rows[i].X===l.holes[i],"literal hole");for(let k of ["D","G","X","H"])assert(b[k]===l[k],"literal");
let p1=build(6,6,true,true,false,1),f=prefix(p1).F,bs=suffix(p1),reps=priorWalsh.rep,rows=signed(p1,f,bs,reps);
assert(rows.length===235&&rows.every((x,i)=>x===priorWalsh.F[i]&&x===authorWalsh.rows[i]),"Walsh");
let work=2*p1.work,joins=0;for(let r of reps){let ids=[];for(let i=0;i<36;i++)if(BigInt(r.rep)&(1n<<BigInt(i)))ids.push(i);if(ids.length){let lo=ids[0],hi=ids.at(-1);work+=p1.steps.slice(lo,hi+1).reduce((z,s)=>z+s.size,0);joins+=p1.steps[hi].outN;}}
assert(work===authorWalsh.work&&joins===authorWalsh.joins,"work");
let mixed=mixedPeer(p1,priorWalsh,rows,priorMixed,a);assert(JSON.stringify(mixed.G)===JSON.stringify(authorMixed.G)&&JSON.stringify(mixed.H)===JSON.stringify(authorMixed.H)&&mixed.num===authorMixed.num&&mixed.den===authorMixed.den,"author mixed");
console.log(JSON.stringify({norm:{a,b,l},walsh:{rows,work,joins,naive:235*p1.work},mixed},null,2));
