
function independentSpin14(rows,rv){
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n},masks=(n,k)=>{let a=[];for(let x=0;x<(1<<n);x++)if(pop(x)===k)a.push(x);return a},key=(x,y,n)=>x|(y<<n),rot=(x,p)=>{let z=0;for(let j=0;j<14;j++)if(x&(1<<j))z|=1<<((j+14-p)%14);return z};
function hop(word,n,P,cb){for(let s=0;s<2;s++)for(let i=0;i<n;i++)if(word&(1<<(s*n+i)))for(let j of [i-1,i+1]){if(!P&&(j<0||j>=n))continue;j=(j+n)%n;let a=s*n+i,b=s*n+j;if(word&(1<<b))continue;let k=word^(1<<a),sg=(pop(word&((1<<a)-1))+pop(k&((1<<b)-1)))%2?1:-1;cb(k^(1<<b),sg)}}
let up=masks(14,7),mup=new Map(up.map((x,i)=>[x,i])),words=[],I=[],diag=[],adj=[],fullMap=new Map();
for(let x of up)for(let p=0;p<14;p++){let a=key(x,1<<p,14);fullMap.set(a,words.length);words.push(a);I.push(mup.get(rot(x,p)));diag.push((x>>p)&1)}
let links=0;for(let w of words){let a=[];hop(w,14,true,(z,sg)=>{if(sg!==-1||!fullMap.has(z))throw Error('literal full');a.push(fullMap.get(z));links++});adj.push(a)}
let seen=new Uint8Array(words.length),todo=[0];seen[0]=1;for(let i=0;i<todo.length;i++)for(let j of adj[todo[i]])if(!seen[j]){seen[j]=1;todo.push(j)}if(todo.length!==words.length)throw Error('conn');
for(let i=0;i<adj.length;i++)for(let j of adj[i])if(!adj[j].includes(i))throw Error('reverse');
const parse=s=>{let [a,b=""]=s.split('.');return[BigInt(a+b),10n**BigInt(b.length)]};
function evalFull(qq,U){let q=qq.map(BigInt),[u,d]=parse(U),N=0n,H=0n,lo=null,hi=null;for(let i=0;i<words.length;i++){let v=q[I[i]],h=u*BigInt(diag[i])*v;for(let j of adj[i])h-=d*q[I[j]];if(v<=0n)throw Error('q');N+=v*v;H+=v*h;if(lo===null||h*lo[1]<lo[0]*v)lo=[h,v];if(hi===null||h*hi[1]>hi[0]*v)hi=[h,v]}return{N,H,lo:[lo[0],lo[1]*d],hi:[hi[0],hi[1]*d],d}}
let l=masks(7,2),loc=[],lm=new Map();for(let x of l)for(let y of l){let w=key(x,y,7);lm.set(w,loc.length);loc.push(w)}
let products=[];for(let a of loc)for(let b of loc){let x=(a&127)|((b&127)<<7),y=(a>>7)|((b>>7)<<7);products.push(key(x,y,14))}
const idxP=w=>{let x=w&16383,y=w>>14,a=lm.get(key(x&127,y&127,7)),b=lm.get(key(x>>7,y>>7,7));return a===undefined||b===undefined?-1:a*loc.length+b};
let prodAdj=[],prodD=[],internal=0,external=0;for(let w of products){let a=[];prodD.push(pop((w&16383)&(w>>14)));hop(w,14,true,(z,sg)=>{let j=idxP(z);if(j<0){external++;return}if(sg!==-1)throw Error('product sign');a.push(j);internal++});prodAdj.push(a)}
let out=[];for(let s of rows){let z=evalFull(s.p.q,s.U),r=s.r;
if(z.N!==14n*BigInt(r.N)||z.H!==14n*BigInt(r.H)||z.lo[0]*BigInt(r.lo[1])!==z.lo[1]*BigInt(r.lo[0])||z.hi[0]*BigInt(r.hi[1])!==z.hi[1]*BigInt(r.hi[0]))throw Error('full q');
let q=s.s.q.map(BigInt),qp=products.map((w,i)=>q[Math.floor(i/loc.length)]*q[i%loc.length]),N=0n,H=0n,[u,d]=parse(s.U);for(let i=0;i<qp.length;i++){let v=qp[i],h=u*BigInt(prodD[i])*v;for(let j of prodAdj[i])h-=d*qp[j];N+=v*v;H+=v*h}
if(N!==BigInt(s.t.N)**2n||H!==2n*BigInt(s.t.N)*BigInt(s.t.H))throw Error('full product');
out.push({U:s.U,fullN:String(z.N),fullH:String(z.H),lo:z.lo.map(String),hi:z.hi.map(String),prodN:String(N),prodH:String(H),d:String(d)});}
let ch=masks(14,8),idx=new Map(ch.map((x,i)=>[x,i])),cr=ch.map(w=>{let a=[];for(let i=0;i<14;i++)if(w&(1<<i))for(let j of [(i+13)%14,(i+1)%14])if(!(w&(1<<j)))a.push(idx.get(w^(1<<i)^(1<<j)));return a});
let qf=Float64Array.from(ch,()=>1),work=new Float64Array(ch.length),it=0;for(let k=0;k<3000;k++){let mx=0;for(let i=0;i<ch.length;i++){let v=20*qf[i];for(let j of cr[i])v+=qf[j];work[i]=v;mx=Math.max(mx,v)}let e=0;for(let i=0;i<ch.length;i++){work[i]/=mx;e=Math.max(e,Math.abs(work[i]-qf[i]))}[qf,work]=[work,qf];it=k+1;if(e<1e-13)break}
let qround=Array.from(qf,x=>Math.max(1,Math.round(1e9*x)));if(qround.join()!=rv.q.join()||it!==rv.iterations)throw Error('charge proposal');
let q0=new Map(),rr=new Map(),inside=0,leak=0;for(let i=0;i<ch.length;i++){let a=0,b=0,j=0;for(let k=0;k<14;k++)if(ch[i]&(1<<k)){if(j++%2)a|=1<<k;else b|=1<<k}q0.set(key(a,b,14),BigInt(qround[i]));q0.set(key(b,a,14),-BigInt(qround[i]))}
const db=w=>pop((w&16383)&(w>>14));for(let [w,v]of q0)hop(w,14,true,(z,sg)=>{if(db(z)===1){rr.set(z,(rr.get(z)||0n)+BigInt(sg)*v);leak++}else{if(!q0.has(z)||q0.get(z)*v*BigInt(sg)>=0n)throw Error('gauge');inside++}});for(let [w,v]of rr)if(!v)rr.delete(w);
let q1=new Map([...q0].map(([w,v])=>[w,10n*v]));for(let [w,v]of rr)q1.set(w,-v);
function ev(q){let N=0n,H=0n,links=0;for(let [w,v]of q){N+=v*v;H+=10n*BigInt(db(w))*v*v;hop(w,14,true,(z,sg)=>{let b=q.get(z);if(b!==undefined){H+=BigInt(sg)*v*b;links++}})}return{N:String(N),H:String(H),size:q.size,links}}
let a=ev(q0),b=ev(rr),c=ev(q1);for(let [x,y]of [[a,rv.a],[b,rv.b],[c,rv.c]])for(let k of ["N","H","size","links"])if(x[k]!==y[k])throw Error('rescue '+k);if(inside!==rv.inside||leak!==rv.leaks)throw Error('rescue links');
return{fullRows:words.length,links,products:products.length,internal,external,out,rescue:{it,inside,leak,a,b,c}}}

function extra14(rows,summary,peer){
let R=10n**115n,T=10n**12n,K=10n**60n,F=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),C=(a,b)=>-F(-a,b),sqrt=n=>{let lo=0n,hi=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(hi-lo>1n){let m=(hi+lo)/2n;if(m*m<=n)lo=m;else hi=m}return lo},parse=s=>{let [a,b=""]=s.split('.');return[BigInt(a+b),10n**BigInt(b.length)]},sub=(a,b)=>[a[0]*b[1]-b[0]*a[1],a[1]*b[1]],floor=x=>String(F(T*x[0],x[1])),ceil=x=>String(C(T*x[0],x[1]));
let [x0,x1]=summary.primary.root.map(BigInt),S=10n**24n,poly=x=>x**3n-S*x*x-2n*S*S*x+S**3n;if(poly(x0)>=0n||poly(x1)<=0n||x1-x0!==1n)throw Error('root');
let f0=[2n*S*S-4n*x1*x1,S*S],f1=[2n*S*S-4n*x0*x0,S*S],m0=[2n*S**4n-x1**4n,S**4n],m1=[2n*S**4n-x0**4n,S**4n];if([floor(f0),ceil(f1)].join()!=summary.primary.free.join()||[floor(m0),ceil(m1)].join()!=summary.primary.M4.join())throw Error('free');
let out=[];for(let i=0;i<rows.length;i++){let r=rows[i],z=peer.out[i],U=parse(r.U),L=z.lo.map(BigInt),E=[BigInt(z.fullH),BigInt(z.fullN)*BigInt(z.d)],P=[BigInt(z.prodH),BigInt(z.prodN)*BigInt(z.d)],sqr=sqrt((U[0]*U[0]+16n*U[1]*U[1])*K*K),dlo=[2n*(U[0]*K-sqr-1n),U[1]*K],dhi=[2n*(U[0]*K-sqr),U[1]*K],a={U:r.U,groundS3:[floor(L),ceil(E)],freeGain:floor(sub(L,f1)),M4separation:floor(sub(m0,E)),productU:ceil(P),physicalMargin:floor(sub(L,P)),priorDimer:[floor(dlo),ceil(dhi)],priorDimerMarginUpper:ceil(sub(L,dlo)),freeProductMargin:floor(sub(f0,P))};if(JSON.stringify(a)!==JSON.stringify(summary.primary.result[i]))throw Error('summary '+JSON.stringify(a));out.push(a)}
let res=peer.rescue,L=peer.out[3].lo.map(BigInt),E0=[BigInt(res.a.H),BigInt(res.a.N)],E1=[BigInt(res.c.H),BigInt(res.c.N)],r={rescueU:ceil(E1),margin:floor(sub(L,E1)),baseGain:floor(sub(E0,E1))};if(JSON.stringify(r)!==JSON.stringify(summary.rescue))throw Error('rescue summary');
return {out,r,free:[floor(f0),ceil(f1)],M4:[floor(m0),ceil(m1)],root:[String(x0),String(x1)]}
}

function checkProps(rows){const pop=x=>{let n=0;while(x){x&=x-1;n++}return n},masks=(n,k)=>Array.from({length:1<<n},(_,i)=>i).filter(x=>pop(x)===k),rot=(x,p,n)=>{let z=0;for(let j=0;j<n;j++)if(x&(1<<j))z|=1<<((j+n-p)%n);return z},build=(n,a,b,P,rel)=>{let am=masks(n,a),bm=rel?[1]:masks(n,b),words=[],mp=new Map(),d=[];for(let x of am)for(let y of bm){mp.set(x|(y<<n),words.length);words.push([x,y]);d.push(pop(x&y))}let adj=words.map(([x,y])=>{let a=[];for(let s=0;s<2;s++){let w=s?y:x;for(let i=0;i<n;i++)if(w&(1<<i))for(let j of [i-1,i+1]){if(!P&&(j<0||j>=n))continue;j=(j+n)%n;if(w&(1<<j))continue;let z=w^(1<<i)^(1<<j),u=s?x:z,v=s?z:y;if(rel&&s){u=rot(x,j,n);v=1}a.push(mp.get(u|(v<<n)))}}return a});return{adj,d,a,b}},g=build(14,7,1,true,true),l=build(7,2,2,false,false);
function replay(g,u,cap){let q=Float64Array.from(g.d,()=>1),z=new Float64Array(q.length),iter=0;for(let k=0;k<cap;k++){let max=0;for(let i=0;i<q.length;i++){let v=(20+u*Math.min(g.a,g.b)-u*g.d[i])*q[i];for(let j of g.adj[i])v+=q[j];z[i]=v;max=Math.max(max,v)}let e=0;for(let i=0;i<q.length;i++){z[i]/=max;e=Math.max(e,Math.abs(z[i]-q[i]))}[q,z]=[z,q];iter=k+1;if(e<1e-13)break}return{iterations:iter,q:Array.from(q,v=>Math.max(1,Math.round(v*1e9)))}}return rows.map(s=>{let a=replay(g,Number(s.U),3000),b=replay(l,Number(s.U),2000);if(a.q.join()!=s.p.q.join()||b.q.join()!=s.s.q.join()||a.iterations!==s.p.iterations||b.iterations!==s.s.iterations)throw Error('proposal '+s.U);return{U:s.U,high:a.iterations,local:b.iterations}})}

if(typeof require!=="undefined"&&require.main===module){let fs=require("fs"),[r,v,s]=process.argv.slice(2).map(x=>JSON.parse(fs.readFileSync(x,'utf8')));let p=independentSpin14(r,v);console.log(JSON.stringify({p,summary:extra14(r,s,p),proposals:checkProps(r)}))}
