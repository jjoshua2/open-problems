function audit(w,co,oldSel,prior,expected,selected,result){
const ck=(x,m)=>{if(!x)throw Error(m)},abs=x=>x<0n?-x:x,B=2**18;
let pop=new Uint8Array(B);for(let i=1;i<B;i++)pop[i]=pop[i>>1]+(i&1);
let edge=[],idx=(x,y)=>((x+6)%6)+6*((y+6)%6),pow=Array.from({length:36},(_,i)=>2**i);
for(let i=0;i<36;i++)for(let [dx,dy]of [[1,0],[0,1]]){let j=idx(i%6+dx,(i/6|0)+dy);edge.push([Math.min(i,j),Math.max(i,j)])}
edge.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);ck(new Set(edge.map(x=>x.join(','))).size===72,'graph');
let e=edge.map(([i,j])=>{let a=pow[i],b=pow[j],p=a-1,r=b-1;return [a%B,a>=B?a/B:0,b%B,b>=B?b/B:0,p%B,Math.floor(p/B),r%B,Math.floor(r/B),a,b]});
function row(s,cb){let l=s%B,h=Math.floor(s/B),c=0;for(let [a,A,b,J,p,P,r,R,x,y]of e){
 let oi=!!((l&a)|(h&A)),oj=!!((l&b)|(h&J));if(oi&&oj){c++;continue}if(oi===oj)continue;
 if(cb){let n=pop[l&p]+pop[h&P]+pop[l&r]+pop[h&R]-(oi?1:0);cb(oi?s-x+y:s-y+x,n%2?1n:-1n)}
 }return c}
function add(m,k,v){m.set(k,(m.get(k)||0n)+v)}
function H(q){let out=new Map,n=0;for(let [s,v]of q){ck(pop[s%B]+pop[Math.floor(s/B)]===13,'particle');if(!v)continue;let c=row(s,(t,z)=>{add(out,t,z*v);n++});add(out,s,10n*BigInt(c)*v);ck(out.size<=2000000&&n<=8000000,'action cap')}return {out,n,keys:out.size}}
let P=new Map(w.states.map((s,i)=>[Number(s),BigInt(w.coeff[i])])),tmp=new Map;ck(P.size===5920,'seed');
for(let [s,v]of P)row(s,(t,z)=>{if(!P.has(t))add(tmp,t,-z*v)});
co=co.map(BigInt);let A=new Map([...P].map(([s,v])=>[s,v*co[0]]));for(let [s,v]of tmp)if(v){let c=row(s);ck(c<=6,'charge');A.set(s,co[c+1]*BigInt(840/(1+c))*v)}P.clear();tmp.clear();ck(A.size===117036,'A');
let ha=H(A),HA=ha.out;ck(ha.n===5120368&&ha.keys===1373697,'prior action');
let n=0n,hh=0n;for(let [s,v]of A){n+=v*v;hh+=v*HA.get(s)}ck(hh*114620896535941992434535728285238584721005604529n===-879999390772831650770940714953799443903493138730n*n,'base Rayleigh');
let oldS=oldSel.map(Number),set=new Set(oldS),good=0;ck(set.size===32768,'old selected');for(let [s,v]of HA)if(!A.has(s)&&v&&(abs(v)>12147469505137730617784n||abs(v)===12147469505137730617784n&&s<=10256263492)){ck(set.has(s),'old threshold');good++}ck(good===32768,'old threshold count');
let U=[...A.keys(),...oldS],r=[],d=[],mx=0n,md=1n;function round(a,b){let sign=a<0n?-1n:1n;return sign*((abs(a)*2n+b)/(2n*b))}
for(let s of U){let z=(HA.get(s)||0n)+8n*(A.get(s)||0n),den=10n*BigInt(row(s))+8n;r.push(z);d.push(den);if(abs(z)*md>mx*den){mx=abs(z);md=den}}
const [q0,q1]=prior.jac.witness.coeff.map(BigInt),q=new Map;for(let i=0;i<U.length;i++){let s=U[i],v=q0*(A.get(s)||0n)+q1*round(1000000000n*r[i]*md,d[i]*mx);if(v)q.set(s,v)}
ck(q.size===149804,'q support');HA.clear();A.clear();r=[];d=[];set.clear();
let oldN=0n;for(let v of q.values())oldN+=v*v;ck(oldN===BigInt(prior.jac.witness.N),'old N');
let hq=H(q),out=hq.out,oldE=0n;for(let [s,v]of q)oldE+=v*out.get(s);ck(oldE===BigInt(prior.jac.witness.H),'old H');
ck(hq.n===6588088&&hq.keys===1948233,'new action');
 // Alternate batched stable exact sorting: retain top32768 after every 32768 new candidates.
let top=[],exterior=0,cmp=(a,b)=>a[1]>b[1]?-1:a[1]<b[1]?1:a[0]-b[0];
for(let [s,v]of out)if(!q.has(s)&&v){top.push([s,abs(v)]);exterior++;if(top.length===32768){top.sort(cmp);top.length=16384}}
top.sort(cmp);top.length=16384;
let cutoff=top[top.length-1],shell=top.map(x=>x[0]).sort((a,b)=>a-b);U=[...q.keys(),...shell];ck(U.length===166188,'union');ck(JSON.stringify(shell.map(String))===JSON.stringify(selected),'new selected exact masks');
let idxSet=new Set(U);ck(idxSet.size===U.length,'disjoint');let maxR=0n,maxJ=0n,maxD=1n;for(let s of U){let v=(out.get(s)||0n)+8n*(q.get(s)||0n),den=10n*BigInt(row(s))+8n;if(abs(v)>maxR)maxR=abs(v);if(abs(v)*maxD>maxJ*den){maxJ=abs(v);maxD=den}}
let V=U.map(s=>{let v=(out.get(s)||0n)+8n*(q.get(s)||0n),den=10n*BigInt(row(s))+8n;return [q.get(s)||0n,round(v*1000000000n,maxR),round(v*1000000000n*maxD,den*maxJ)]});
let rawNz=V.filter(v=>v[1]).length,jacNz=V.filter(v=>v[2]).length,ids=new Map(U.map((s,i)=>[s,i]));
let G=Array.from({length:3},()=>Array(3).fill(0n)),K=Array.from({length:3},()=>Array(3).fill(0n)),links=0,outside=0,unique=0;
for(let i=0;i<U.length;i++){
 let s=U[i],v=V[i],hh=0n,c=row(s,(t,z)=>{let j=ids.get(t);if(j===undefined){outside++;return}links++;hh+=z*V[j][0];if(j>i){unique++;let w=V[j];for(let a=0;a<3;a++)for(let b=0;b<3;b++)K[a][b]+=z*(v[a]*w[b]+w[a]*v[b])}});
 hh+=10n*BigInt(c)*v[0];ck(hh===(out.get(s)||0n),'gather');
 for(let a=0;a<3;a++)for(let b=0;b<3;b++){let z=v[a]*v[b];G[a][b]+=z;K[a][b]+=10n*BigInt(c)*z}
 ck(links+outside<=8000000,'contraction cap');
}
ck(unique*2===links,'undirected edges');
let rows={blocked:false,oldSupport:q.size,newSupport:U.length,priorKeys:ha.keys,priorActions:ha.n,newKeys:hq.keys,newActions:hq.n,exteriorNonzero:exterior,boundary:[String(cutoff[0]),String(cutoff[1])],links,outside,G:G.map(r=>r.map(String)),K:K.map(r=>r.map(String)),rawNz,jacNz};
ck(JSON.stringify(rows)===JSON.stringify(expected),'exact author rows');
let T=10n**12n,F=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),C=(a,b)=>-F(-a,b),arms={};
for(let [name,i]of [['raw',1],['jac',2]]){
 let n=G[0][0],m=G[i][i],c=G[0][i],h=K[0][0],k=K[i][i],j=K[0][i],gramDet=n*m-c*c;ck(n>0n&&gramDet>0n,'gram PD');
 let [l,u]=result[name].interval.map(BigInt);ck(u-l===1n,'one tick');
 let minors=t=>{let a=T*h-t*n,b=T*j-t*c,d=T*k-t*m;return [a,a*d-b*b]};let L=minors(l),U=minors(u);ck(L[0]>0n&&L[1]>0n&&U[0]>0n&&U[1]<=0n,'Sylvester');
 let [x,y]=result[name].witness.coeff.map(BigInt),N=x*x*n+2n*x*y*c+y*y*m,E=x*x*h+2n*x*y*j+y*y*k;
 ck(N===BigInt(result[name].witness.norm)&&E===BigInt(result[name].witness.H)&&U[1]===BigInt(result[name].witness.det)&&N>0n&&E*T<=u*N,'existing witness');
 let g1=F(h*T-u*n,n),g2=C(h*T-l*n,n);ck(g1===BigInt(result[name].gainFloor)&&g2===BigInt(result[name].gainCeil),'gain');
 let material=-7726152938081n-u>=20187330290n,stretch=1000n*u+7928026240978371n<=10000000000000n;ck(material===result[name].material&&stretch===result[name].stretch,'gates');
 arms[name]={interval:[String(l),String(u)],gramDet:String(gramDet),lowerMinors:L.map(String),upperMinors:U.map(String),gain:[String(g1),String(g2)],material,stretch};
}
let mg=BigInt(arms.raw.interval[0])-BigInt(arms.jac.interval[1]);ck(mg===BigInt(result.matchedGainFloor)&&mg>=1000000000n,'matched');
return {rows,uniqueInternal:unique,totalDirected:links+outside,oldBaseN:String(n),oldBaseH:String(hh),arms,matchedGainFloor:String(mg),matchedPass:true}
}
if(typeof module!=='undefined'&&require.main===module){let fs=require('fs'),r=x=>JSON.parse(fs.readFileSync(x));console.log(JSON.stringify(audit(r('base-witness.json'),r('base-coeff.json'),r('old-selected.json'),r('prior-result.json'),r('rows.json'),r('selected.json'),r('result.json')),null,2))}
