function phys(L,ob,m,rows,C,ext,high,old,expected){
const check=(b,s)=>{if(!b)throw Error(s)},S=10n**12n,D=48000000000n,fl=(a,b)=>a<0n?-((-a+b-1n)/b):a/b,ce=(a,b)=>-fl(-a,b),max=(a,b)=>a>b?a:b,min=(a,b)=>a<b?a:b,js=(x)=>JSON.stringify(x);
const pairs=[],id=new Map,A=Array.from({length:18},()=>[]),edge=[];
for(let x=0;x<6;x++)for(let y=0;y<3;y++){let a=3*x+y;let b=3*((x+1)%6)+y;edge.push([Math.min(a,b),Math.max(a,b),x===5?-1:1]);if(y<2)edge.push([a,a+1,1]);}
for(let [a,b,t] of edge){A[a].push(b);A[b].push(a)}for(let a=0;a<18;a++)for(let b=a+1;b<18;b++){id.set(a*18+b,pairs.length);pairs.push([a,b])}
const hops=pairs.map(([a,b])=>[...A[a].filter(x=>x!==b).map(x=>id.get(Math.min(x,b)*18+Math.max(x,b))),...A[b].filter(x=>x!==a).map(x=>id.get(Math.min(x,a)*18+Math.max(x,a)))]);
const ds=pairs.map(([a,b])=>{let z=new Int8Array(18).fill(-1),q=[a];z[a]=0;for(let i=0;i<q.length;i++)for(let j of A[q[i]])if(z[j]<0){z[j]=z[q[i]]+1;q.push(j)}return z[b]});
check(js(pairs)===js(L.pairs)&&js(ds)===js(L.d),'mask census');hops.forEach((v,i)=>check(js(v.slice().sort((a,b)=>a-b))===js(L.hops[i].slice().sort((a,b)=>a-b))&&new Set(v).size===v.length&&v.every(j=>hops[j].includes(i)),'hops'));
check(js(edge.map(x=>x.join()).sort())===js(L.edges.map(x=>[Math.min(x[0],x[1]),Math.max(x[0],x[1]),x[2]].join()).sort()),'edges');
const g=m.G.map(r=>r.map(BigInt)),h=m.H.map(r=>r.map(BigInt));
function det(A){if(A.length===1)return A[0][0];return A[0].reduce((s,x,i)=>s+(i%2?-1n:1n)*x*det(A.slice(1).map(r=>r.filter((_,j)=>j!==i))),0n)}
let exact=rows.map(r=>{let v=r.coeff.map(BigInt),z=r.sub,n=v.length,nm=0n,den=0n;for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let factor=(i===j?1n:2n)*v[i]*v[j];nm+=factor*h[z[i]][z[j]];den+=factor*g[z[i]][z[j]]*8n}
const lo=BigInt(r.lower12),up=ce(nm*S,den);check(String(nm)===r.num&&String(den)===r.den&&String(up)===r.upper12&&String(ce(nm*S,den*18n))===r.site12&&up>=lo&&den>0n,'rayleigh');for(let i=1;i<=n;i++){let a=z.slice(0,i),pg=det(a.map(i=>a.map(j=>g[i][j]))),ph=det(a.map(i=>a.map(j=>S*h[i][j]-8n*lo*g[i][j])));check(pg>0n&&ph>0n&&String(pg)===r.Pg[i-1]&&String(ph)===r.Ph[i-1],'det');}return {sub:z,upper12:String(up),lower12:r.lower12,clearsNear:up<BigInt(ob.lower12)}});
let U=BigInt(exact.at(-1).upper12),diag=L.diag.map(BigInt);
function floor(w,lambda4,obs,sel=ds.map(x=>true)){let q=w.map(BigInt), best=null;check(q.every(x=>x>0n),'positive');for(let i=0;i<q.length;i++)if(sel[i]){let z=-diag[i]*q[i]-12n*10n**9n*lambda4*BigInt(obs[i])*q[i];for(let j of hops[i])if(sel[j])z-=D*q[j];let val=fl(z*S,D*q[i]);best=best===null?val:min(best,val)}return best}
function B(sel){let cross=sel.map((x,i)=>x?hops[i].filter(j=>!sel[j]):[]);return Math.max(...cross.map(r=>r.reduce((s,j)=>s+hops[j].filter(k=>sel[k]).length,0)))}
const zero=ds.map(()=>0),near=ds.map(x=>x<=2),np=near.filter(Boolean).length,nf=floor(ob.weights,0n,zero,near);
let rn=0n,rd=0n;for(let i=0;i<near.length;i++)if(near[i]){let w=BigInt(ob.weights[i]);rn-=diag[i]*w*w;rd+=D*w*w;for(let j of hops[i])if(near[j])rn-=D*w*BigInt(ob.weights[j])}
check(np===78&&String(nf)===ob.lower12&&String(ce(rn*S,rd))===ob.upper12&&String(rn)===ob.num&&String(rd)===ob.den,'near block');
let nearB=B(near),schur=exact.map(r=>{let z=nf-BigInt(r.upper12);return{sub:r.sub,positive:z>0n,lower12:String(z>0n?fl(z*z*S,BigInt(nearB)*S*S+z*z):0n)}});
let tabs=[];for(let x of C.rows){if(x.nonwin){tabs.push(x);continue}let l=BigInt(x.lambda4),obs=x.name==='distance'?ds:ds.map(d=>Number(d>=Number(x.name.slice(3)))),f=floor(x.weights,l,obs);let b=x.type==='upper'?ce(4n*(U-f),l):fl(4n*(f-U),-l);check(String(f)===x.floor12&&String(b)===x.bound12,'direct tilt');tabs.push(x)}
let caps=[];for(let x of C.controls){let sel=ds.map(d=>d>=x.k),lo=floor(x.weights,0n,zero,sel),b=B(sel),gap=lo-U,cap=gap>0n?ce(BigInt(b)*S**3n,BigInt(b)*S*S+gap*gap):S;check(lo===BigInt(x.lo)&&b===x.B&&String(cap)===x.cap12&&sel.filter(Boolean).length===x.rank,'far schur');caps.push({k:x.k,cap})}
let ex=ext.concat(high).map(x=>{let lam=BigInt(x.lambda),f=floor(x.weights,4n*lam,ds.map(d=>Number(d>=3))),gap=f-U,b=max(0n,fl(gap,-lam));check(f===BigInt(x.floor12)&&b===BigInt(x.lower12),'extended');return{lambda:x.lambda,floor12:String(f),lower12:String(b),Tmax12:String(max(0n,fl(gap,15n)))}});
let tales=[];for(let k=2;k<=5;k++){let r=C.rows.filter(x=>x.name==='d>='+k),a=BigInt(r.find(x=>x.type==='lower').bound12),b=BigInt(r.find(x=>x.type==='upper').bound12);if(k>=3)b=min(b,caps.find(x=>x.k===k).cap);if(k===3)a=ex.reduce((s,r)=>max(s,BigInt(r.lower12)),max(a,BigInt(schur.at(-1).lower12)));tales.push({k,lower12:String(a),upper12:String(b)})}
let mr=C.rows.filter(x=>x.name==='distance'),mean=[String(max(BigInt(mr.find(x=>x.type==='lower').bound12),S+tales.reduce((s,x)=>s+BigInt(x.lower12),0n))),String(min(BigInt(mr.find(x=>x.type==='upper').bound12),S+tales.reduce((s,x)=>s+BigInt(x.upper12),0n)))];
let fact=1n;for(let i=1n;i<=70n;i++)fact*=i;let e=0n,den=1n;for(let i=0n;i<=70n;i++){if(i>0n)den*=i;e+=15n**i*(fact/den)}check(e>1969110n*fact,'entropy');
const thermal=expected.thermal.map(x=>{let [a,b]=x.T.split('/').map(BigInt),best=0n,lam=0;for(let z of ex){let n=max(0n,fl((BigInt(z.floor12)-U)*b-15n*a*S,-BigInt(z.lambda)*b));if(n>best){best=n;lam=z.lambda}}return{T:x.T,lower12:String(best),lambda:lam}});
let oo=old.full.rows.find(x=>x.name==='d>=2'&&x.type==='lower'),of=floor(oo.weights,BigInt(oo.lambda4),ds.map(x=>Number(x>=2)));check(String(of)===oo.floor12,'old tilt');let T2=expected.T2.map(x=>{let [a,b]=x.T.split('/').map(BigInt);return {T:x.T,lower12:String(max(0n,fl((of-U)*b-15n*a*S,8n*b)))}});
check(BigInt(ob.upper12)<U+15n*152n*S/10000n,'near Rayleigh obstruction budget .0152');
const result={extendedRows:ex,schur,B:nearB,tail:tales,mean,thermal,T2};check(js(result)===js(expected),'physical exact result');return{masks:pairs.length,near:np,diagRows:diag.length,dim:1969110,minorChecks:2*rows.reduce((s,x)=>s+x.sub.length,0),exact,physical:result,nearRayleigh:[String(rn),String(rd)]};
}
module.exports=phys;