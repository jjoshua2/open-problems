
function check(x,m){if(!x)throw Error(m)}
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n},pair=(a,b)=>a<b?[a,b]:[b,a],key=(a,b)=>pair(a,b).join(',');
function graph(n,edges){let m=new Map;for(let [a,b] of edges){check(a!==b,'loop');let k=key(a,b);check(!m.has(k),'duplicate edge');m.set(k,pair(a,b))}let adj=Array.from({length:n},()=>[]);for(let [a,b] of m.values()){adj[a].push(b);adj[b].push(a)}return {n,edges:[...m.values()],adj}}
function honey(L){let id=(x,y,s)=>2*(((x+L)%L)*L+(y+L)%L)+s,es=[];for(let x=0;x<L;x++)for(let y=0;y<L;y++)for(let [dx,dy] of [[0,0],[-1,0],[0,-1]])es.push([id(x,y,0),id(x+dx,y+dy,1)]);return graph(2*L*L,es)}
function square(L){let id=(x,y)=>((x+L)%L)*L+(y+L)%L,es=[];for(let x=0;x<L;x++)for(let y=0;y<L;y++)es.push([id(x,y),id(x+1,y)],[id(x,y),id(x,y+1)]);return graph(L*L,es)}
function line(G){let I=Array.from({length:G.n},()=>[]);for(let [i,[a,b]] of G.edges.entries()){I[a].push(i);I[b].push(i)}let edges=[];for(let e of I)for(let i=0;i<e.length;i++)for(let j=i+1;j<e.length;j++)edges.push([e[i],e[j]]);return {...graph(G.edges.length,edges),cliques:I}}
function matching(G){check(G.edges.length%2===0,'odd number of center edges');let parent=Array(G.n).fill(-2),parentEdge=Array(G.n).fill(-1),inc=Array.from({length:G.n},()=>[]);for(let [i,[a,b]] of G.edges.entries()){inc[a].push([b,i]);inc[b].push([a,i])}
 let seq=[0];parent[0]=-1;for(let i=0;i<seq.length;i++){let a=seq[i];for(let [b,j] of inc[a])if(parent[b]===-2){parent[b]=a;parentEdge[b]=j;seq.push(b)}}check(seq.length===G.n,'connected');
 let owner=G.edges.map(e=>e[0]),count=Array(G.n).fill(0);for(let o of owner)count[o]++;
 for(let i=seq.length-1;i>0;i--){let a=seq[i],p=parent[a],j=parentEdge[a];if(count[a]%2){let o=owner[j],n=o===a?p:a;count[o]--;count[n]++;owner[j]=n}}
 check(count.every(x=>x%2===0),'even orientation');let list=Array.from({length:G.n},()=>[]);for(let [i,a] of owner.entries())list[a].push(i);let mat=[];for(let x of list)for(let i=0;i<x.length;i+=2)mat.push(pair(x[i],x[i+1]));check(new Set(mat.flat()).size===G.edges.length&&mat.length*2===G.edges.length,'perfect');return mat
}
function geomTest(){let rows=[];for(let L of [4,5,7])for(let [name,G] of [['kagome',honey(L)],['checkerboard',square(L)],['crossedruby',line(honey(L))]]){
 let X=line(G),q=G.adj[0].length;check(G.adj.every(a=>a.length===q),'regular center');check(X.adj.every(a=>a.length===2*(q-1)),'physical degree');let sc=Array(X.n).fill(0),ec=new Map;for(let c of X.cliques){check(c.length===q,'clique');for(let i of c)sc[i]++;for(let i=0;i<c.length;i++)for(let j=i+1;j<c.length;j++){let k=key(c[i],c[j]);ec.set(k,(ec.get(k)||0)+1)}}
 check(sc.every(x=>x===2)&&ec.size===X.edges.length&&[...ec.values()].every(x=>x===1),'clique incidence');
 let pairS=Array(X.n).fill(0),pairE=new Map;for(let [a,b] of G.edges){let s=new Set([...X.cliques[a],...X.cliques[b]]);check(s.size===2*q-1,'pair support');for(let i of s)pairS[i]++;for(let c of [X.cliques[a],X.cliques[b]])for(let i=0;i<c.length;i++)for(let j=i+1;j<c.length;j++){let k=key(c[i],c[j]);pairE.set(k,(pairE.get(k)||0)+1)}}
 check(pairS.every(x=>x===2*q-1)&&pairE.size===X.edges.length&&[...pairE.values()].every(x=>x===q),'pair entropy cover');
 let mat=null;if(X.n%2===0){mat=matching(G);let es=new Set(X.edges.map(x=>x.join(',')));check(mat.every(x=>es.has(x.join(','))),'matching physical');}else{let bad=false;try{matching(G)}catch(e){bad=true}check(bad,'odd rejection')}
 rows.push({name,L,centers:G.n,site:X.n,edges:X.edges.length,q,cliqueSite:2,cliqueBond:1,pairSite:2*q-1,pairBond:q,perfectMatching:mat!==null,matching:mat})
 }return rows}
function symp(a,b,n){let m=(1<<n)-1;return (pop((a&m)&(b>>n))+pop((a>>n)&(b&m)))&1}
function phase(a,b,n){let m=(1<<n)-1,x=a&m,z=a>>n,y=b&m,w=b>>n;let t=(pop(x&z)+pop(y&w)-pop((x^y)&(z^w))+2*pop(z&y))%4;return(t+4)%4}
function subspaces(n){let d=1<<(2*n),cur=[[0]];for(let r=0;r<n;r++){let next=new Map;for(let s of cur)for(let a=1;a<d;a++){if(s.includes(a)||s.some(b=>symp(a,b,n)))continue;let t=[...s,...s.map(b=>a^b)].sort((x,y)=>x-y),k=t.join(',');if(!next.has(k))next.set(k,t)}cur=[...next.values()]}return cur}
function basis(s,n){let span=new Set([0]),out=[];for(let a of s)if(!span.has(a)){out.push(a);for(let b of [...span])span.add(a^b)}check(out.length===n,'basis');return out}
function signed(s,n,si){let p=new Map([[0,1]]);for(let [i,a] of basis(s,n).entries()){let e=si>>i&1?-1:1;for(let [b,v] of [...p.entries()]){let t=phase(a,b,n);check(!(t&1),'anticommutation in group');p.set(a^b,e*v*(t===2?-1:1))}}return p}
function physPauli(axis,i,j,n){let m=(1<<i)|(1<<j);return axis===0?m:axis===1?m|(m<<n):m<<n}
function stabTest(n){let sps=subspaces(n),edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);let count=0,bells=0,least=0,nonedgeTest=0;
 for(let S of sps)for(let si=0;si<1<<n;si++){let st=signed(S,n,si),E=0,marked=new Set,res=0;let vals=edges.map(([i,j])=>[0,1,2].map(a=>st.get(physPauli(a,i,j,n))||0));
 for(let [k,[i,j]] of edges.entries()){let v=vals[k];E+=v.reduce((a,b)=>a+b,0);let non=v.filter(x=>x!==0);if(non.length>=2){check(non.length===3&&v[0]*v[1]*v[2]===-1,'Bell product');check(!marked.has(i)&&!marked.has(j),'Bell isolated');marked.add(i);marked.add(j);bells++}}
 for(let [k,[i,j]] of edges.entries()){let v=vals[k];if(marked.has(i)||marked.has(j)){if(v.filter(x=>x!==0).length<2)check(v.every(x=>x===0),'Bell cross expectation')}else {check(v.filter(x=>x!==0).length<=1,'residual axis');res+=v.reduce((a,b)=>a+b,0)}}
 check(2*res>=-(n-marked.size),'residual clique lower');check(2*E>=-3*marked.size-(n-marked.size),'energy Bell+res');least=Math.min(least,E);count++
 }return {n,spaces:sps.length,count,bells,leastH4:least}}
function spectra(q,paired){
 // doubled total spin multiplicities by coupling each spin half to existing highest-weight tower
 const addSpin=(a,b)=>{let out=[];for(let j=Math.abs(a-b);j<=a+b;j+=2)out.push(j);return out};
 function mulSpin(k){let m=new Map([[0,1]]);for(let i=0;i<k;i++){let z=new Map;for(let [s,n] of m)for(let j of addSpin(s,1))z.set(j,(z.get(j)||0)+n);m=z}return m}
 let ev=new Map,put=(e,m)=>{check(Number.isInteger(e),'integer H4');ev.set(e,(ev.get(e)||0)+m)};
 // H4=2(S_tot²−q·3/4)
 if(!paired){for(let [j,m] of mulSpin(q))put((j*(j+2)-3*q)/2,m*(j+1))}
 else{let l=mulSpin(q-1);for(let [a,ma] of l)for(let [b,mb] of l)for(let t of addSpin(a,b))for(let j of addSpin(t,1)){
 let outer=(a*(a+2)+b*(b+2)-6*(q-1))/2,central=(j*(j+2)-t*(t+2)-3)/2;put(outer+central,ma*mb*(j+1))
 }}
 let N=paired?2*q-1:q,dim=1<<N,edges=[];let cliques=paired?[[...Array.from({length:q},(_,i)=>i)],[0,...Array.from({length:q-1},(_,i)=>q+i)]]:[[...Array.from({length:q},(_,i)=>i)]];
 for(let c of cliques)for(let i=0;i<c.length;i++)for(let j=i+1;j<c.length;j++)edges.push([c[i],c[j]]);
 let H=Array.from({length:dim},(_,i)=>{let m=new Map([[i,0n]]);for(let [a,b] of edges){let u=(i>>a^i>>b)&1;m.set(i,m.get(i)+(u?-1n:1n));if(u){let k=i^(1<<a)^(1<<b);m.set(k,(m.get(k)||0n)+2n)}}return [...m.entries()].filter(x=>x[1]!==0n)});
 function mulH(M){return H.map(r=>{let z=Array(dim).fill(0n);for(let [k,a] of r)for(let j=0;j<dim;j++)if(M[k][j])z[j]+=a*M[k][j];return z})}
 let I=Array.from({length:dim},(_,i)=>Array.from({length:dim},(_,j)=>i===j?1n:0n)),M=I,trace=[];
 for(let k=0;k<ev.size;k++){let t=M.reduce((a,r,i)=>a+r[i],0n),z=[...ev].reduce((a,[e,m])=>a+BigInt(m)*BigInt(e)**BigInt(k),0n);check(t===z,'trace moments');trace.push(String(t));M=mulH(M)}
 M=I;for(let e of ev.keys()){let Z=mulH(M);for(let i=0;i<dim;i++)for(let j=0;j<dim;j++)Z[i][j]-=BigInt(e)*M[i][j];M=Z}
 check(M.every(r=>r.every(x=>x===0n)),'annihilating polynomial');return {q,paired,N,dim,hist:[...ev].sort((a,b)=>a[0]-b[0]),trace,annihilator:true}
}

function rubyCore(){let rows=[];for(let L of [4,5,7]){let G=line(honey(L)),X=line(G),map=new Map(G.edges.map((e,i)=>[e.join(','),i])),tri=[],count=Array(G.edges.length).fill(0);
 for(let a=0;a<G.n;a++)for(let b of G.adj[a])if(b>a)for(let c of G.adj[b])if(c>b&&G.adj[a].includes(c)){let r=[map.get(key(a,b)),map.get(key(a,c)),map.get(key(b,c))];check(r.every(x=>x!==undefined),'triangle edges');tri.push(r);for(let i of r)count[i]++}
 check(count.every(x=>x===1),'each physical site in unique core triangle');let same=new Set;for(let r of tri)for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)same.add(key(r[i],r[j]));check(same.size===X.n&&X.edges.length===3*X.n,'same cross counts');
 for(let [a,b] of G.edges)check(G.adj[a].filter(c=>G.adj[b].includes(c)).length===1,'one common dual neighbor');
 for(let c of X.cliques)check(c.map(i=>c.filter(j=>j!==i&&same.has(key(i,j))).length).every(x=>x===1),'same pairs per tetra');
 rows.push({L,coreTriangles:tri.length,sameBonds:same.size,crossBonds:X.edges.length-same.size,physicalSites:X.n})
 }return rows}

function randomCrossCounts(){let rows=Array.from({length:4},()=>({selected:0,rootSame:0,rootCross:0,leafSame:0,leafCross:0})),total=0;
 function visit(p,rem){if(rem.length){for(let x of rem)visit([...p,x],rem.filter(y=>y!==x));return}total++;let rank=new Map(p.map((x,i)=>[x,i])),a=['C','D','E'].filter(x=>rank.get(x)<rank.get('B')),b=['C','F','G'].filter(x=>rank.get(x)<rank.get('A'));if(a.length<b.length)return;let r=a.length,w=a.length>b.length?2:1,z=rows[r];z.selected+=w;z.rootSame+=w*Number(a.includes('C'));z.rootCross+=w*a.filter(x=>x!=='C').length;z.leafSame+=w*Number(a.includes('D')&&a.includes('E'));z.leafCross+=w*Number(a.includes('C'))*a.filter(x=>x!=='C').length}
 visit([],['A','B','C','D','E','F','G']);return {total,rows}}

function fullPauli(axis,i,n){let m=1<<i;return axis===0?m:axis===1?m|(m<<n):m<<n}
function rotateCheck(n){let sp=subspaces(n),edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);const Q=1105,rots=[
 [[Q,0,0],[0,Q,0],[0,0,Q]],
 [[3*221,-4*221,0],[4*221,3*221,0],[0,0,Q]],
 [[Q,0,0],[0,5*85,-12*85],[0,12*85,5*85]],
 [[8*65,0,15*65],[0,Q,0],[-15*65,0,8*65]]
 ];
 const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),col=(i,a)=>rots[i].map(r=>r[a]);for(let i=0;i<4;i++)for(let a=0;a<3;a++)for(let b=0;b<3;b++)check(dot(col(i,a),col(i,b))===(a===b?Q*Q:0),'orthogonal rational rotation');
 let count=0,bellPairs=0,residualComponents=0,nonaxis=0,min=Infinity;for(let S of sp)for(let si=0;si<1<<n;si++){let st=signed(S,n,si),vals=edges.map(([i,j])=>[0,1,2].flatMap(a=>[0,1,2].map(b=>({a,b,v:st.get(fullPauli(a,i,n)^fullPauli(b,j,n))||0}))).filter(x=>x.v!==0));
 let E4scaled=0,marked=new Set,axis=Array(n).fill(-1),adj=Array.from({length:n},()=>[]),bell=[];
 for(let [k,[i,j]] of edges.entries()){let v=vals[k];E4scaled+=v.reduce((s,p)=>s+p.v*dot(col(i,p.a),col(j,p.b)),0);if(v.some(p=>p.a!==p.b))nonaxis++;
  if(v.length>=2){check(v.length===3&&new Set(v.map(p=>p.a)).size===3&&new Set(v.map(p=>p.b)).size===3,'full Bell axes');check(!marked.has(i)&&!marked.has(j),'Bell isolate');marked.add(i);marked.add(j);bell.push(k);bellPairs++;check(v.reduce((s,p)=>s+p.v*dot(col(i,p.a),col(j,p.b)),0)>=-3*Q*Q,'Bell rotated norm')}
 }
 for(let [k,[i,j]] of edges.entries()){let v=vals[k];if(marked.has(i)||marked.has(j)){if(!bell.includes(k))check(v.length===0,'all cross-axis outside Bell zero');continue}
  check(v.length<=1,'residual rank≤1');if(!v.length)continue;let p=v[0];check(axis[i]===-1||axis[i]===p.a,'site axis');check(axis[j]===-1||axis[j]===p.b,'site axis');axis[i]=p.a;axis[j]=p.b;adj[i].push([j,p.v]);adj[j].push([i,p.v])
 }
 let seen=new Set,ER=0;
 for(let start=0;start<n;start++)if(!marked.has(start)&&!seen.has(start)){let group=[start],sign=new Map([[start,1]]);seen.add(start);for(let k=0;k<group.length;k++){let a=group[k];for(let [b,s] of adj[a]){let v=sign.get(a)*s;if(!sign.has(b)){group.push(b);seen.add(b);sign.set(b,v)}else check(sign.get(b)===v,'consistent signs')}}
  let v=[0,0,0],e=0;for(let i of group){let a=col(i,axis[i]===-1?0:axis[i]);for(let k=0;k<3;k++)v[k]+=sign.get(i)*a[k]}
  for(let i of group)for(let j of group)if(i<j){let k=edges.findIndex(e=>e[0]===i&&e[1]===j),p=vals[k];check(p.length===1&&p[0].a===axis[i]&&p[0].b===axis[j]&&p[0].v===sign.get(i)*sign.get(j),'closure in clique');e+=p[0].v*dot(col(i,p[0].a),col(j,p[0].b))}
  check(2*e===dot(v,v)-group.length*Q*Q&&2*e>=-group.length*Q*Q,'rotated clique sum square');ER+=e;residualComponents++;
 }
 check(2*ER>=-(n-marked.size)*Q*Q,'residual cap');check(2*E4scaled>=(-3*marked.size-(n-marked.size))*Q*Q,'rotated Bell+res cap');min=Math.min(min,E4scaled);count++;
 }return {n,count,bellPairs,residualComponents,nonaxis,rotatedEnergyH4NumeratorMin:min,rotationDenSquared:Q*Q}
}

function referenceControl(){
 const g=(a,b)=>{while(b){[a,b]=[b,a%b]}return a<0n?-a:a},Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let c=g(a,b);return[a/c,b/c]},add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>Q(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),eq=(a,b)=>a[0]*b[1]===a[1]*b[0],parse=s=>Q(...String(s).split('/')),fmt=a=>a.join('/');
 const z=Q(0),one=Q(1),eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?one:z)),ma=(a,b)=>a.map((r,i)=>r.map((x,j)=>add(x,b[i][j]))),ms=(a,b)=>a.map(r=>r.map(x=>mul(x,b))),prod=(a,b)=>a.map(r=>b[0].map((_,j)=>r.reduce((s,x,k)=>add(s,mul(x,b[k][j])),z))),matEq=(a,b)=>a.every((r,i)=>r.every((v,j)=>eq(v,b[i][j])));
 function H4(n){let d=1<<n,M=Array.from({length:d},()=>Array(d).fill(z));for(let i=0;i<d;i++)for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){let f=(i>>a^i>>b)&1;M[i][i]=add(M[i][i],Q(f?-1:1));if(f){let j=i^(1<<a)^(1<<b);M[j][i]=add(M[j][i],Q(2))}}return M}
 function sw(n,a,b){let d=1<<n,M=Array.from({length:d},()=>Array(d).fill(z));for(let i=0;i<d;i++){let f=(i>>a^i>>b)&1;let j=f?i^(1<<a)^(1<<b):i;M[j][i]=one}return M}
 function partial(M,n,root){let d=1<<(n-1),lift=(i,b)=>{let lo=i&((1<<root)-1),hi=(i>>root)<<(root+1);return lo|hi|(b<<root)};return Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>add(M[lift(i,0)][lift(j,0)],M[lift(i,1)][lift(j,1)])))}
 let triTests=[],tetTests=[];
 for(let [u,v,root] of [["13","13",0],["7","7",0],["1","13/4",1],["1","14/5",1],["2560/703","4096/703",0],["auto","auto",0],["29/10","29/10",0]]){
 let U,V;if(u==="auto"){let p=Q(36),q=Q(25),t=div(p,q),t2=mul(t,t),t3=mul(t2,t);U=div(mul(Q(8),t2),sub(sub(add(Q(3),mul(Q(9),t)),mul(Q(3),t2)),t3));V=mul(t,U)}else{U=parse(u);V=parse(v)}
 let I=eye(8),Pu=ms(ma(I,ms(sw(3,0,2),Q(-1))),Q(1,2)),Ph=ms(ma(H4(3),ms(I,Q(3))),Q(1,6)),Pv=ma(ma(I,ms(Pu,Q(-1))),ms(Ph,Q(-1)));check([Pu,Pv,Ph].every(p=>matEq(prod(p,p),p)),'triangle idempotents');
 let Z=add(add(mul(Q(2),U),mul(Q(2),V)),Q(4)),R=ms(ma(ma(ms(Pu,U),ms(Pv,V)),Ph),div(one,Z)),T=partial(R,3,root),I2=eye(4),P0=ms(ma(I2,ms(sw(2,0,1),Q(-1))),Q(1,2)),P1=ma(I2,ms(P0,Q(-1)));
 let ps,pt;if(root===1){ps=div(U,add(add(U,V),Q(2)));pt=div(add(V,Q(2)),mul(Q(3),add(add(U,V),Q(2))))}else{ps=div(add(U,mul(Q(3),V)),mul(Q(4),add(add(U,V),Q(2))));pt=div(add(add(mul(Q(3),U),V),Q(8)),mul(Q(12),add(add(U,V),Q(2))))}
 check(matEq(T,ma(ms(P0,ps),ms(P1,pt))),'triangle exact marginal');triTests.push({u:fmt(U),v:fmt(V),root,ps:fmt(ps),pt:fmt(pt)})
 }
 for(let r of ["5","261/100"]){let R=parse(r),r2=mul(R,R),r3=mul(r2,R),Z=add(add(mul(Q(2),r3),mul(Q(9),r2)),Q(5)),H=H4(4),I=eye(16),spec=[-6,-2,6],P=spec.map(e=>{let p=I;for(let f of spec)if(f!==e)p=ms(prod(p,ma(H,ms(I,Q(-f)))),Q(1,e-f));return p}),M=ms(ma(ma(ms(P[0],r3),ms(P[1],r2)),P[2]),div(one,Z)),T=partial(M,4,0),I3=eye(8),Ph=ms(ma(H4(3),ms(I3,Q(3))),Q(1,6)),Pl=ma(I3,ms(Ph,Q(-1))),pl=div(add(r3,mul(Q(3),r2)),mul(Q(2),Z)),ph=div(add(mul(Q(3),r2),Q(5)),mul(Q(4),Z));check(matEq(T,ma(ms(Pl,pl),ms(Ph,ph))),'tetra exact marginal');tetTests.push({r,pl:fmt(pl),ph:fmt(ph)})}
 // pair leaf reference marginal I/2 by exact singlet/triplet projector trace
 let r=Q(33,20),I=eye(4),P0=ms(ma(I,ms(sw(2,0,1),Q(-1))),Q(1,2)),P1=ma(I,ms(P0,Q(-1))),M=ms(ma(ms(P0,r),P1),div(one,add(r,Q(3))));check(matEq(partial(M,2,0),ms(eye(2),Q(1,2))),'pair exact marginal');
 return {triTests,tetTests,pair:"33/20",allPassed:true}
}

const A=(x,m)=>{if(!x)throw Error(m)},B=10n**72n,O=10n**12n,F=(n,d)=>{A(d>0n,'den');return n>=0n?n/d:-((-n+d-1n)/d)},C=(n,d)=>-F(-n,d),min=(xs)=>xs.reduce((a,b)=>a<b?a:b),max=(xs)=>xs.reduce((a,b)=>a>b?a:b);
const I=(n,d=1n)=>[F(BigInt(n)*B,BigInt(d)),C(BigInt(n)*B,BigInt(d))];
function parse(s){s=String(s);if(s.includes('/'))return I(...s.split('/'));let sign=s.startsWith('-')?-1n:1n;s=s.replace(/^[-+]/,'');let [i,f='']=s.split('.');return I(sign*BigInt((i||'0')+f),10n**BigInt(f.length))}
const Z=I(0),ONE=I(1),TWO=I(2),HALF=I(1,2),QUART=I(1,4);
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return[F(min(p),B),C(max(p),B)]},div=(a,b)=>{A(b[0]>0n,'div positive');let l=a.flatMap(x=>b.map(y=>F(x*B,y))),u=a.flatMap(x=>b.map(y=>C(x*B,y)));return[min(l),max(u)]},sc=(a,n,d=1)=>mul(a,I(n,d)),sum=a=>a.reduce(add,Z),cap=(a,b)=>[min([a[0],b[0]]),min([a[1],b[1]])],mx=(a,b)=>[max([a[0],b[0]]),max([a[1],b[1]])];
function sq(a){if(a[0]>=0n)return mul(a,a);if(a[1]<=0n)return mul(neg(a),neg(a));return[0n,C(max(a.map(x=>x*x)),B)]}
function sqrtI(n){let v=BigInt(n)*B*B,l=0n,h=1n;while(h*h<=v)h*=2n;while(h-l>1n){let m=(h+l)/2n;if(m*m<=v)l=m;else h=m}return l*l===v?[l,l]:[l,h]}
const sqrt2=sqrtI(2);
function expEndpoint(x){if(x<0n)return div(ONE,expEndpoint(-x));let a=[x,x],k=0;while(a[1]>B/8n){a=div(a,TWO);k++}let term=ONE,s=ONE;for(let j=1;j<=48;j++){term=div(mul(term,a),I(j));s=add(s,term)}
 let next=div(mul(term,a),I(49)),ratio=div(a,I(50)),tail=div(next,sub(ONE,ratio));s[1]+=tail[1];while(k--)s=sq(s);return s}
function ex(a){return[expEndpoint(a[0])[0],expEndpoint(a[1])[1]]}
function lnNear(a){A(a[0]>=B&&a[1]<=2n*B,'ln near');let t=div(sub(a,ONE),add(a,ONE)),t2=sq(t),term=t,s=Z;for(let k=1;k<=181;k+=2){s=add(s,div(term,I(k)));term=mul(term,t2)}s[1]+=div(term,sc(sub(ONE,t2),183))[1];return sc(s,2)}
const LN2=lnNear(TWO);
function logEndpoint(x){A(x>0n,'positive ln');let k=0,a=[x,x];while(a[1]>2n*B){a=div(a,TWO);k++}while(a[0]<B){a=sc(a,2);k--}A(a[1]<=2n*B,'scale ln');return add(lnNear(a),sc(LN2,k))}
function ln(a){return[logEndpoint(a[0])[0],logEndpoint(a[1])[1]]}

const val=(a)=>[String(a[0]),String(a[1])],absI=a=>mx(a,neg(a));
function ipow(a,n){if(n<0)return div(ONE,ipow(a,-n));let r=ONE;for(let j=0;j<n;j++)r=mul(r,a);return r}
function fmtLo(a,n=12){return String(F(a[0]*10n**BigInt(n),B))}
function fmtHi(a,n=12){return String(C(a[1]*10n**BigInt(n),B))}
const CLASS=I(-3,8);
function cliqueLine(hist,q,paired,r){let R=parse(r),beta=sc(ln(R),4),Z=sum(hist.map(([e,m])=>sc(ipow(R,-e),m))),A0=sc(ln(Z),1,paired?2*q-1:q),b=sc(beta,paired?q:1,paired?2*q-1:2);return {name:(paired?"pair":"clique")+"-"+q+"-r"+r,A:A0,b,Z:val(Z)}}
function tri(r){let R=parse(r),b=sc(ln(R),2,3),p=div(add(R,TWO),sc(add(R,ONE),6)),lR=ln(div(sc(R,3),add(R,TWO))),A0=add(add(sub(ln(sc(add(R,ONE),4)),sc(b,3,4)),ln(p)),sc(lR,1,4));return {A:A0,b,c:sub(b,lR)}}
function path(v){let V=parse(v),b=sc(ln(V),2,3),A0=sub(ln(sc(add(V,TWO),2,3)),sc(b,1,2));return {A:A0,b}}
function kagMark(r,v){let t=tri(r),p=path(v),b=sc(add(sc(add(t.b,sc(t.c,1,2)),2),p.b),1,3),A0=sc(add(sc(t.A,2),p.A),1,3);return {name:"kagome-markov-"+r+"-"+v,A:A0,b}}
function tet(r){let R=parse(r),r2=sq(R),b=ln(R),Rl=div(sc(mul(r2,add(R,I(3))),2),add(sc(r2,3),I(5))),lr=ln(Rl),A0=add(sub(ln(sc(add(sc(r2,3),I(5)),1,4)),sc(b,3,2)),sc(lr,1,2));return {A:A0,b,c:sub(b,sc(lr,2,3))}}
function checkerMark(p,q,r){
 let T=Number(p)/Number(q),P=BigInt(p),Q=BigInt(q),num=8n*P*P*Q,den=3n*Q**3n+9n*P*Q*Q-3n*P*P*Q-P**3n;A(den>0n,'triangle balance positive');
 // u=num/den, v=num*P/(den*Q); R=3(u+3v)/(3u+v+8)=(P/Q)^2 exact cross multiply
 A(3n*num*(Q+3n*P)*Q*Q===P*P*(3n*num*Q+num*P+8n*den*Q),'tri exact balance');
 let u=I(num,den),v=I(num*P,den*Q),a=sc(ln(v),2,3),d=sub(ln(u),sc(ln(v),1,3)),Z=add(add(sc(u,2),sc(v,2)),I(4)),c=sub(sub(ln(Z),sc(a,1,2)),sc(d,1,4)),pt=div(add(add(sc(u,3),v),I(8)),sc(add(add(u,v),TWO),12)),R=I(P*P,Q*Q),A3=add(add(c,ln(pt)),sc(ln(R),1,4)),t4=tet(r),b4=add(t4.b,t4.c);
 return{name:"checkerboard-markov-"+p+"/"+q+"-"+r,A:sc(add(A3,t4.A),1,2),b:sc(add(d,b4),1,2)}
}
function pairRef(r){let R=parse(r),b=ln(R);return{A:sub(ln(sc(add(R,I(3)),1,2)),sc(b,1,4)),b,c:Z}}
function rubyMark(C,rs){let A0=Z,cs=Z,cc=Z;for(let i=0;i<4;i++){let r=i===0?{A:LN2,b:Z,c:Z}:i===1?pairRef(rs[0]):i===2?tri(rs[1]):tet(rs[2]),d=C.rows[i];A0=add(A0,sc(r.A,d.selected,5040));cs=add(cs,sc(add(sc(r.b,d.rootSame),sc(r.c,d.leafSame)),2,10080));cc=add(cc,sc(add(sc(r.b,d.rootCross),sc(r.c,d.leafCross)),1,10080))}
 return{name:"crossedruby-random-"+rs.join("-"),A:add(A0,sc(absI(sub(cs,cc)),1,4)),b:cc,cs:val(cs),cc:val(cc)}
}
function starLine(rec,beta){let hist=new Map;for(let r of rec)for(let e of r.lo)hist.set(e,(hist.get(e)||0)+(r.m===6?1:2));A([...hist.values()].reduce((a,b)=>a+b,0)===4096,'star dim');let B0=parse(beta),Zup=sum([...hist].map(([e,m])=>sc(ex(neg(mul(B0,I(e,1000000)))),m)));return{name:"star-archived-spectrum-"+beta,A:sc(ln(Zup),1,12),b:sc(B0,3,4),Z:val(Zup)}}
function oldStar(beta,Zup){return{name:"star-frozen-Z-"+beta,A:sc(ln(parse(Zup)),1,12),b:sc(parse(beta),3,4)}}
function evalLine(line,U){let s=add(line.A,mul(line.b,CLASS)),gap=sub(CLASS,U),T=div(gap,s);
 let t=F(T[0]*1000000n,B);while(sub(gap,mul(I(t,1000000),s))[0]<=0n)t--;
 A(sub(ONE,mul(I(t,1000000),line.b))[0]>0n,'positive affine slope');let margin=sub(gap,mul(I(t,1000000),s)),nextMargin=sub(gap,mul(I(t+1n,1000000),s));A(nextMargin[1]<=0n,'next grid no strict for selected line');
 return {name:line.name,intercept:val(line.A),slope:val(line.b),entropyAtClass:val(s),entropyUpper:fmtHi(s),Tmicro:String(t),marginLower:fmtLo(margin,18),nextMarginUpper:fmtHi(nextMargin,18),...line.Z?{partitionInterval:line.Z}:{},...line.cs?{cs:line.cs,cc:line.cc}:{}}
}
function proofRows(spectra,rec,C){
 let data=[
 {id:"Heisenberg/kagome_inf",U:"-4339677/10000000",L:"-111499/250000",q:3}, 
 {id:"Heisenberg/checkerboard_inf",U:"-510783873/1000000000",L:"-109/200",q:4},
 {id:"Heisenberg/crossedruby_inf",U:"-493540241/1000000000",L:"-541/1000",q:4}];
 let out=[];
 for(let d of data){let U=parse(d.U),L=parse(d.L),q=d.q,Emax=I(q-1,4),gap=sub(CLASS,U),range=sub(Emax,L),lines=[{name:"dimension",A:LN2,b:Z},cliqueLine(spectra.find(s=>s.q===q&&!s.paired).hist,q,false,q===3?"83/60":"127/100"),cliqueLine(spectra.find(s=>s.q===q&&s.paired).hist,q,true,q===3?"143/100":"129/100")];
 if(q===3)lines.push(kagMark("13","13/4"),kagMark("7","14/5"),oldStar("273/100","7100206526980331431/1000000000000"),oldStar("249/100","1415363731638300719/500000000000"),oldStar("219/100","919283585766562443/1000000000000"),starLine(rec,"81/50"));
 if(d.id.includes("checkerboard"))lines.push(checkerMark(8,5,"5"),checkerMark(36,25,"261/100"));
 if(d.id.includes("crossedruby"))lines.push(rubyMark(C,["33/20","29/10","261/100"]));
 let records=lines.map(l=>evalLine(l,U)),best=records.reduce((a,b)=>BigInt(a.Tmicro)>=BigInt(b.Tmicro)?a:b);
 let rows=[];for(let t of [0,25000,50000,75000,100000,125000,150000,175000,200000,225000,250000]){let T=I(t,1000000),E=add(U,mul(T,LN2)),used="dimension";for(let line of lines){let den=sub(ONE,mul(T,line.b));if(den[0]<=0n)continue;let v=div(add(U,mul(T,line.A)),den);if(v[1]<E[1]){E=v;used=line.name}}
 let g=mx(Z,sub(CLASS,E)),distance=div(g,range),robust=div(g,sub(Emax,CLASS));rows.push({Tmicro:t,energyUpper:fmtHi(E),distanceLower:fmtLo(distance),robustnessLower:fmtLo(robust),used,positive:g[0]>0n})
 }
 let overlap=div(sub(Emax,CLASS),sub(Emax,U));
 out.push({...d,stabClass:"-3/8",Emax:fmtHi(Emax),gap:fmtLo(gap),groundDistance:fmtLo(div(gap,range)),groundRobustness:fmtLo(div(gap,sub(Emax,CLASS))),groundProjectorOverlapUpper:fmtHi(overlap),best,records,rows})
 }return out
}

function main(star){let g={geometry:geomTest(),stabilizers:[2,3,4].map(stabTest),spectra:[spectra(3,false),spectra(3,true),spectra(4,false),spectra(4,true)]},ruby=rubyCore(),random=randomCrossCounts(),rot=[2,3,4].map(rotateCheck),ref=referenceControl();return {geometry:g,ruby,random,rotation:rot,reference:ref,thermal:proofRows(g.spectra,star,random)}}
if(typeof require!=='undefined'&&require.main===module){let fs=require('fs');console.log(JSON.stringify(main(JSON.parse(fs.readFileSync(process.argv[2],'utf8'))),null,2))}
