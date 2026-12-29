function run(input){
const S=10n**12n,N14=16384,mask=N14-1,assert=(x,m)=>{if(!x)throw Error(m)},pc=x=>{let n=0;while(x){x&=x-1;n++}return n},db=w=>pc((w&mask)&(w>>14)),abs=x=>x<0n?-x:x;
let acts=[];function action(q,name){let y=new Map(),links=0,wrap=0,positive=0,add=(i,v)=>y.set(i,(y.get(i)||0n)+v);
for(let [w,v] of q){let up=w&mask,dn=w>>14;if(pc(up)!==4||pc(dn)!==4||v===0n)throw Error('word');let d=db(w);if(d)add(w,10n*BigInt(d)*v);
for(let spin=0;spin<2;spin++){let z=spin?dn:up;for(let j=0;j<14;j++){let k=(j+1)%14;if(((z>>j)^(z>>k))&1){let nz=z^((1<<j)|(1<<k)),sg=j===13?1n:-1n,ww=spin?up+nz*N14:nz+dn*N14;add(ww,sg*v);links++;if(j===13)wrap++;if(sg>0n)positive++}}}}
for(let [w,v]of y)if(!v)y.delete(w);assert(y.size<=1002001&&links<=20000000,'cap');acts.push({name,in:q.size,out:y.size,links,wrap,positive});return y}
function dot(a,b){let s=0n;for(let [w,v]of a)s+=v*(b.get(w)||0n);return s}
let masks=[];for(let x=0;x<N14;x++)if(pc(x)===8)masks.push(x);assert(masks.length===3003&&input.q.length===3003,'seed');let q0=new Map();for(let i=0;i<masks.length;i++){let z=masks[i],x=0,y=0,k=0;for(let j=0;j<14;j++)if(z>>j&1){if(k++%2)x|=1<<j;else y|=1<<j}let v=BigInt(input.q[i]);q0.set(x+y*N14,v);q0.set(y+x*N14,-v)}
let h0=action(q0,'old H A0'),r=new Map([...h0].filter(([w])=>db(w)===1)),A=new Map([...q0].map(([w,v])=>[w,10n*v]));for(let [w,v]of r)A.set(w,-v);
let B=action(A,'shared H A'),C0=action(B,'shared H² A'),Dq=new Map(),ks=new Set([...A.keys(),...B.keys()]);for(let w of ks){let v=(B.get(w)||0n)+10n*(A.get(w)||0n),d=10n+10n*BigInt(db(w));assert(600n%d===0n,'preconditioner');if(v)Dq.set(w,600n/d*v)}
let HC=action(C0,'raw H³ A'),HD=action(Dq,'preconditioned H D');
let old={N:dot(A,A),H:dot(A,B),size:A.size},q0mom={N:dot(q0,q0),H:dot(q0,h0),size:q0.size},rnorm=dot(r,r);assert(old.N===BigInt(input.c.N)&&old.H===BigInt(input.c.H)&&old.size===input.c.size&&q0mom.N===BigInt(input.a.N)&&q0mom.H===BigInt(input.a.H)&&rnorm===BigInt(input.rnorm)&&r.size===input.b.size,'old exact');
function det(m){if(m.length===1)return m[0][0];if(m.length===2)return m[0][0]*m[1][1]-m[0][1]*m[1][0];return m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])-m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])+m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0])}
const minors=m=>m.map((_,i)=>det(m.slice(0,i+1).map(r=>r.slice(0,i+1)))),pd=m=>minors(m).every(x=>x>0n);
function span(v,h){let G=v.map(a=>v.map(b=>dot(a,b))),K=v.map(a=>h.map(b=>dot(a,b)));assert(pd(G)&&K.every((r,i)=>r.every((x,j)=>x===K[j][i])),'PD/symmetric');let mat=t=>K.map((r,i)=>r.map((x,j)=>x*S-t*G[i][j]));let l=-20000000000000n,u=-9544138872615n;assert(pd(mat(l))&&!pd(mat(u)),'bracket');while(u-l>1n){let m=(l+u)>>1n;if(pd(mat(m)))l=m;else u=m}return{G,K,gramMinors:minors(G),ticks:[l,u],lowMinors:minors(mat(l)),upperMinors:minors(mat(u))}}
let rank2=span([A,B],[B,C0]),raw=span([A,B,C0],[B,C0,HC]),pre=span([A,B,Dq],[B,C0,HD]),oldL=old.H*S/old.N-1n,gain=oldL-pre.ticks[1],rawGain=oldL-raw.ticks[1],matched=raw.ticks[0]-pre.ticks[1];
return JSON.parse(JSON.stringify({q0mom,rnorm,rSize:r.size,old,acts,rank2,raw,pre,oldL,gain,rawGain,matched,primary:gain>=40095508708n,rawPrimary:rawGain>=40095508708n,matchedPass:matched>=1000000000n,stretch:pre.ticks[1]<=-9925093959691n,rawStretch:raw.ticks[1]<=-9925093959691n},(_,x)=>typeof x==='bigint'?String(x):x))}
if(typeof module!=='undefined'&&require.main===module){let fs=require('fs');console.log(JSON.stringify(run(JSON.parse(fs.readFileSync('U10-rescue.json','utf8'))),null,2))}
