function computeBudget(data,frozen=null) {
const require=(c,m)=>{if(!c)throw Error(m)};
const vec=[];for(let k=0;k<=2;k++)for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++)for(let z=-1;z<=1;z++)if(x*x+y*y+z*z===k)vec.push([x,y,z]);
require(vec.length===19,"basis");
const ns=38,v=vec.concat(vec),sp=i=>Math.floor(i/19),bit=Array.from({length:ns},(_,i)=>1n<<BigInt(i));
const list=m=>{let a=[];for(let i=0;i<ns;i++)if(m&bit[i])a.push(i);return a;};
const diff=(i,j)=>v[i].reduce((s,x,k)=>s+(x-v[j][k])**2,0);
const key=(i,j)=>[sp(i)+sp(j),...v[i].map((x,k)=>x+v[j][k])].join("|");
const pair=[];for(let i=0;i<ns;i++)for(let j=i+1;j<ns;j++)pair.push([i,j]);
const H=new Map;for(let [i,j] of pair){let h=[];for(let [a,b] of pair){if(key(i,j)!==key(a,b)||[a,b].includes(i)||[a,b].includes(j))continue;
let d=sp(i)===sp(a)&&sp(j)===sp(b)?840/diff(i,a):0,ex=sp(i)===sp(b)&&sp(j)===sp(a)?840/diff(i,b):0;require(Number.isInteger(d)&&Number.isInteger(ex),"integral scale");if(d!==ex)h.push({a,b,integral:BigInt(d-ex)});}
H.set(i*ns+j,h);}
const ref=bit.slice(0,7).concat(bit.slice(19,26)).reduce((x,y)=>x|y,0n);
function excitation(m,i,j,a,b) {if(!(m&bit[i])||!(m&bit[j])||(m&bit[a])||(m&bit[b]))return null;
let occ=list(m),sign=1n;for(let k of [i,j]){let p=occ.indexOf(k);require(p>=0,"annihilation");if(p%2)sign=-sign;occ.splice(p,1);}
for(let k of [b,a]){let p=occ.findIndex(x=>x>k);if(p<0)p=occ.length;if(p%2)sign=-sign;occ.splice(p,0,k);}
return [occ.reduce((x,y)=>x|bit[y],0n),sign];}
const pc=x=>{let n=0;while(x){x&=x-1n;n^=1}return n};
function sector(m){let a=list(m);require(a.length===14&&a.filter(i=>i<19).length===7&&[0,1,2].every(k=>a.reduce((s,i)=>s+v[i][k],0)===0),"sector");return a;}
function neighbors(m,a,emit){for(let u=0;u<a.length;u++)for(let w=u+1;w<a.length;w++){let i=a[u],j=a[w],rm=m^bit[i]^bit[j];let sign=(u+w-1)%2? -1n:1n;
for(let t of H.get(i*ns+j)){if((m&bit[t.a])||(m&bit[t.b]))continue;let s=pc(rm&(bit[t.b]-1n))^pc((rm|bit[t.b])&(bit[t.a]-1n));emit(rm|bit[t.a]|bit[t.b],s?-sign*t.integral:sign*t.integral);}}}
let c=data.cid.map(BigInt),q=data.cidQ.map(BigInt),generated=new Set([ref]);neighbors(ref,sector(ref),x=>generated.add(x));
require(c[0]===ref&&q.length===c.length&&q[0]>0n&&new Set(c).size===277&&generated.size===277&&c.every(x=>generated.has(x)),"CID exact support");
const ops=c.slice(1).map((m,h)=>{let holes=list(ref&~m),added=list(m&~ref);require(holes.length===2&&added.length===2,"double");let op=[...holes,...added],a=excitation(ref,...op);require(a&&a[0]===m,"HF excitation");return {op,coef:q[h+1]*a[1]};});
let quad=new Map,compatible=0;
for(let i=0;i<ops.length;i++)for(let j=i+1;j<ops.length;j++){let x=excitation(c[i+1],...ops[j].op),y=excitation(c[j+1],...ops[i].op);require(Boolean(x)===Boolean(y),"pair order");if(!x)continue;require(x[0]===y[0]&&q[i+1]*ops[j].coef*x[1]===q[j+1]*ops[i].coef*y[1],"even excitations commute");compatible++;quad.set(x[0],(quad.get(x[0])||0n)+2n*q[i+1]*ops[j].coef*x[1]);}
let q4=[...quad].filter(x=>x[1]!==0n);require(q4.every(x=>list(x[0]&~ref).length===4&&x[1]%2n===0n),"quad rank");
// Generate signed group independently by BFS from two adjacent swaps, one reflection, and species exchange.
const coord=new Map(vec.map((x,i)=>[x.join(),i]));
const transform=(f,flip)=>v.map((x,i)=>coord.get(f(x).join())+(sp(i)^flip)*19);
const gens=[transform(x=>[x[1],x[0],x[2]],0),transform(x=>[x[0],x[2],x[1]],0),transform(x=>[-x[0],x[1],x[2]],0),transform(x=>x,1)];
const identity=Array.from({length:ns},(_,i)=>i),G=[identity],seenG=new Set([identity.join()]);
for(let k=0;k<G.length;k++)for(let h of gens){let f=G[k].map(i=>h[i]),key=f.join();if(!seenG.has(key)){seenG.add(key);G.push(f);}}
require(G.length===96,"group order");
function wedge(m,g){let a=list(m).map(i=>g[i]),s=1n;for(let i=0;i<a.length;i++)for(let j=0;j<i;j++)if(a[j]>a[i])s=-s;return[a.reduce((x,i)=>x|bit[i],0n),s];}
const ch=G.map(g=>{let r=wedge(ref,g);require(r[0]===ref,"reference stabilized");return r[1];});
function orbit(m){const out=new Map;for(let i=0;i<G.length;i++){let [x,s]=wedge(m,G[i]);let t=s*ch[i];require(!out.has(x)||out.get(x)===t,"phase stabilizer");out.set(x,t);}return out;}
function orbitRows(map){let seen=new Set,rows=[];for(let x of map.keys()){if(seen.has(x))continue;let images=orbit(x),amp=map.get(x);for(let [y,s] of images){require(map.get(y)===amp*s,"image amplitude");seen.add(y);}let rep=[...images.keys()].reduce((x,y)=>x<y?x:y);rows.push({rep,amp:amp<0n?-amp:amp,size:images.size});}require(seen.size===map.size,"whole support");return rows;}
const cidOrbits=orbitRows(new Map(c.map((x,i)=>[x,q[i]]))), map4=new Map(q4),orbits=orbitRows(map4);require(cidOrbits.length===10&&orbits.length===280,"orbit count");
let chosen=[];if(frozen===null){let sorted=orbits.slice().sort((a,b)=>a.amp>b.amp?-1:a.amp<b.amp?1:a.rep<b.rep?-1:1),remaining=1200;for(let o of sorted){if(o.size<=remaining){chosen.push(o);remaining-=o.size;}}require(remaining===0,"budget");}else{let byRep=new Map(orbits.map(o=>[o.rep,o]));chosen=frozen.map(r=>{let o=byRep.get(BigInt(r.rep));require(o&&o.size===r.size,"held-out orbit");return o;});}
const picked=chosen.flatMap(o=>[...orbit(o.rep).keys()]);require(picked.length===1200&&chosen.length===25&&new Set(picked).size===1200&&picked.every(x=>map4.has(x)),"fixed support");
function contract(det,amp,split){let I=new Map(det.map((m,k)=>[m,k]));require(I.size===det.length&&amp.length===det.length,"support");let N=[0n,0n],K=[0n,0n],X=[0n,0n,0n],E=[0,0,0],ranks={},positive=0,negative=0;
for(let k=0;k<det.length;k++){let m=det[k],a=sector(m),group=k<split?0:1;let ck=amp[k],sq=ck*ck,rank=list(m&~ref).length;ranks[rank]=(ranks[rank]||0)+1;N[group]+=sq;K[group]+=sq*BigInt(a.reduce((s,i)=>s+v[i].reduce((n,x)=>n+x*x,0),0));
for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)if(sp(a[i])===sp(a[j]))X[2*group]-=sq*BigInt(840/diff(a[i],a[j]));
neighbors(m,a,(n,h)=>{let j=I.get(n);if(j===undefined||j<=k)return;let cls=group+(j<split?0:1),prod=2n*ck*amp[j]*h;X[cls]+=prod;E[cls]++;if(h>0n)positive++;else negative++;});}
return {N:N.map(String),K:K.map(String),X:X.map(String),edges:E,ranks,positive,negative};}
const block=contract(c.concat(picked),q.map(x=>2n*q[0]*x).concat(picked.map(x=>map4.get(x))),c.length);
const selected=contract(data.selected.dets.map(BigInt),data.selected.q.map(BigInt),data.selected.dets.length);
const hf=contract([ref],[1n],1);
return {basis:vec,quadNonzero:q4.length,quadTotal:quad.size,compatiblePairs:compatible,group:G.length,cidOrbits:cidOrbits.length,orbitCount:orbits.length,chosen:chosen.map(o=>({rep:String(o.rep),amp:String(o.amp),size:o.size})),block,selected,hf};
}
function interval14(rows,rs){
const S=10n**55n,T=10n**12n,P=10n**20n;
const fl=(a,b)=>a<0n?-((-a+b-1n)/b):a/b,ce=(a,b)=>-fl(-a,b);
function atan(n){let lo=0n,hi=0n;for(let j=0;j<100;j++){let d=BigInt(2*j+1)*n**BigInt(2*j+1),l=fl(S,d),u=ce(S,d);if(j%2){lo-=u;hi-=l}else{lo+=l;hi+=u}}hi+=ce(S,201n*n**201n);return [lo,hi]}
let a=atan(5n),b=atan(239n),pi=[16n*a[0]-4n*b[1],16n*a[1]-4n*b[0]];
function root(n,p){let l=0n,h=1n;while(h**BigInt(p)<=n)h*=2n;while(h-l>1n){let m=(l+h)/2n;if(m**BigInt(p)<=n)l=m;else h=m}return l;}
const counts=Array(17).fill(0);for(let i=-4;i<=4;i++)for(let j=-4;j<=4;j++)for(let k=-4;k<=4;k++){let n=i*i+j*j+k*k;if(n>=1&&n<=16)counts[n]++;}
let xi=[-3n*S,-3n*S],tail=1n;
for(let n=1;n<=16;n++)if(counts[n]){
// Both exp(-π n) and F=∫_0^1 exp(-π n t²)dt, adjacent Taylor partial sums through degree 250/251 using interval terms.
let e=[S,S],eLow=0n,eHigh=0n,fLow=0n,fHigh=0n,evenE,evenF;
for(let j=0;j<=251;j++){
if(j){e=[fl(e[0]*pi[0]*BigInt(n),S*BigInt(j)),ce(e[1]*pi[1]*BigInt(n),S*BigInt(j))]}
let flj=fl(e[0],BigInt(2*j+1)),cej=ce(e[1],BigInt(2*j+1));
if(j%2){eLow-=e[1];eHigh-=e[0];fLow-=cej;fHigh-=flj}else{eLow+=e[0];eHigh+=e[1];fLow+=flj;fHigh+=cej}
if(j===250){evenE=eHigh;evenF=fHigh;}
}
let r=root(BigInt(n)*S*S,2),real=[fl(S*S,r+1n)-2n*evenF,ce(S*S,r)-2n*fLow];
let recip=[fl(eLow*S,pi[1]*BigInt(n)),ce(evenE*S,pi[0]*BigInt(n))];
xi[0]+=BigInt(counts[n])*(real[0]+recip[0]);xi[1]+=BigInt(counts[n])*(real[1]+recip[1]);}
// Tail n>=17: |#vectors norm²=n| <= (2n+1)^3. Both real and reciprocal terms <= exp(-πn)/(π n) <= 20^-n/(3n). Use coarse (2n+1)^3/n<=27 n²; ratios of n² / 20^n <1/16 for n>=17. Thus tail <=18*17²/20^17 * 16/15.
let sum=0n,fac=1n;for(let j=0n;j<=8n;j++){if(j)fac*=j;sum+=3n**j*(40320n/fac)}if(!(pi[0]>3n*S&&sum>20n*40320n))throw Error("Gaussian tail constants");
tail=ce(18n*17n**2n*16n*S,15n*20n**17n);xi[1]+=tail;
if(!(xi[0]>=-2837297480n*S/1000000000n&&xi[1]<=-2837297479n*S/1000000000n))throw Error("Ewald outside prior");
let L=[root(fl(4n*14n*pi[0]*S*S,3n),3),root(ce(4n*14n*pi[1]*S*S,3n),3)+1n];
let kin=[fl(2n*pi[0]*pi[0]*S,L[1]*L[1]),ce(2n*pi[1]*pi[1]*S,L[0]*L[0])],coul=[fl(S**3n,840n*pi[1]*L[1]),ce(S**3n,840n*pi[0]*L[0])];
// use same author inherited broad Ewald to independently compare exact outward interval; sharpened computed xi also available
let old=[-2837297480n*S/1000000000n,-2837297479n*S/1000000000n];
const mad=(x)=>[fl(14n*x[0]*S,2n*L[0]),ce(14n*x[1]*S,2n*L[1])];let m=mad(old),mSharp=mad(xi);
if(rs===.5){kin=kin.map(x=>4n*x);coul=coul.map(x=>2n*x);m=m.map(x=>2n*x);mSharp=mSharp.map(x=>2n*x)}else if(rs!==1)throw Error('density');
const energy=(N,K,X,M)=>[String(fl((kin[0]*K+(X<0n?coul[1]:coul[0])*X+M[0]*N)*T,S*N)),String(ce((kin[1]*K+(X<0n?coul[0]:coul[1])*X+M[1]*N)*T,S*N))];
let N=rows.block.N.map(BigInt),K=rows.block.K.map(BigInt),X=rows.block.X.map(BigInt);let trials={},sharp={};for(let a of [0n,1000n,1079n]){let n=1000000n*N[0]+a*a*N[1],k=1000000n*K[0]+a*a*K[1],x=1000000n*X[0]+1000n*a*X[1]+a*a*X[2];trials[a]=energy(n,k,x,m);sharp[a]=energy(n,k,x,mSharp)};for(let name of ["hf","selected"]){let c=rows[name];trials[name]=energy(BigInt(c.N[0]),BigInt(c.K[0]),BigInt(c.X[0]),m);sharp[name]=energy(BigInt(c.N[0]),BigInt(c.K[0]),BigInt(c.X[0]),mSharp)}
const gain=BigInt(trials["0"][0])-BigInt(trials["1079"][1]);
return {pi:pi.map(String),xi:xi.map(String),tail:String(tail),scale:String(S),counts,L:L.map(String),trials,sharp,gainTotal12:String(gain),gainPerElectron12:String(fl(gain,14n))};
}
const fs=require('node:fs'),crypto=require('node:crypto');const b=fs.readFileSync(process.argv[2]||'input.json');if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!=='5185bd78c67e3af89c75fad45db77bc294915158')throw Error('input pin');const x=JSON.parse(b),r1=computeBudget({cid:x.cid,cidQ:x.rs1q,selected:x.residual1}),r05=computeBudget({cid:x.cid,cidQ:x.rs05q,selected:x.residual05},r1.chosen);console.log(JSON.stringify({contractions:[r1,r05],intervals:[interval14(r1,1),interval14(r05,.5)]},null,2));
