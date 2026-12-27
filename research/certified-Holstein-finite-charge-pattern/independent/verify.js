function independent(ix, chunks, old68, old16) {
const S=10n**12n, M=10n**6n;
const down=(n,d)=>n<0n?-((-n+d-1n)/d):n/d, up=(n,d)=>-down(-n,d);
const insist=(x,msg)=>{if(!x)throw Error(msg)};
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const combine=(arr)=>{let a=[];for(const c of arr){insist(a.length===c.offset&&chunks[c.sha].length===c.count,"chunk index");a.push(...chunks[c.sha]);}return a};
return ix.map(c=>{
const {L,N,boundary}=c;insist(L===2*N&&[6,8,16].includes(L),"geometry");
const states=[];for(let x=0;x<2**L;x++)if(pop(x)===N)states.push(x);
const idx=new Map(states.map((x,k)=>[x,k])), A=states.map(()=>[]), edges=[], def=[];
for(let k=0;k<states.length;k++){let x=states[k],d0=0,d1=0;
for(let i=0;i<L;i++){let j=(i+1)%L,b0=(x>>i)&1,b1=(x>>j)&1;if(b0===b1){if(b0)d1++;else d0++;continue}
let from=b0?i:j,to=b0?j:i, y=x^(1<<from);let sign=(-1)**(pop(x&((1<<from)-1))+pop(y&((1<<to)-1)));if(i===L-1&&boundary==="A")sign=-sign;
insist(sign===1,"CAR");y^=1<<to;let n=idx.get(y);insist(n!==undefined,"sector");A[k].push(n);if(k<n)edges.push([k,n,i,j]);}
insist(d0===d1,"half filling");def.push(d0+d1);}
let q=combine(c.donorQ).map(BigInt),d=combine(c.delta).map(BigInt);
const orig=L===16?{q:combine(old16.q),edges:combine(old16.edges)}:old68.find(x=>x.L===L&&x.pass===5);
insist(q.length===states.length&&q.every((x,i)=>x>0n&&x===BigInt(orig.q[i]))&&d.length===edges.length&&edges.length===orig.edges.length,"donor q/edges");
for(let k=0;k<edges.length;k++){let z=orig.edges[k];insist(d[k]===BigInt(z[L===16?1:5]),"donor delta");if(L!==16)insist(edges[k].every((x,i)=>x===z[i]),"donor mapping");}
let nearest=A.map((a,i)=>-up(S*a.reduce((z,j)=>z+q[j],0n),q[i]));const min=a=>a.reduce((v,w)=>v<w?v:w), base=min(nearest);
let V=Array(q.length).fill(0n);for(let k=0;k<edges.length;k++){let [i,j]=edges[k]; V[i]+=down(100n*d[k]*q[j],q[i]);V[j]+=down(100n*d[k]*q[i],q[j]);}
let ideal=def.map((d,i)=>d===0?i:-1).filter(i=>i>=0), images=ideal.flatMap(i=>A[i]);insist(ideal.length===2&&ideal.every(i=>A[i].length===L)&&images.length===2*L&&new Set(images).size===images.length&&images.every(j=>def[j]===2),"cross norm");
let shift=-9n*BigInt(N)*S/4n, low=BigInt(c.Lbound),U=BigInt(c.Ubound);const test=p=>{let z=shift*p+low*(M-p)-U*M;return z>0n&&z*z>4n*BigInt(L)*p*(M-p)*S*S};
let lo=M/2n,hi=M; insist(!test(lo)&&test(hi),"block endpoints");while(hi-lo>1n){let mid=(lo+hi)/2n;if(test(mid))hi=mid;else lo=mid;}
const results=c.rows.map(r=>{let w=combine(r.q).map(BigInt);insist(w.length===q.length&&w.every(x=>x>0n),"tangent witness");let a=BigInt(r.alpha),lam=BigInt(r.lam);insist([0n,1n,2n].includes(a)&&lam>0n&&["perfect","mean","near"].includes(r.event),"event");
const diag=def.map(d=>r.event==="mean"?lam*S*BigInt(d):d<=(r.event==="perfect"?0:2)?-lam*S:0n);
let local=w.map((x,i)=>diag[i]+down(a*V[i],2n)-up((8n-3n*a)*S*A[i].reduce((z,j)=>z+w[j],0n),8n*x));
let h=shift+down(3n*a*base,8n)+min(local),cert=r.event==="mean"?down(h-U,lam):up(U-h,lam);return {event:r.event,alpha:r.alpha,lam:r.lam,floor:h.toString(),bound:cert.toString()};});
let p=hi*S/M,D=2n*(S-p);for(let r of results)if(r.event==="perfect"&&BigInt(r.bound)<p)p=BigInt(r.bound);else if(r.event==="mean"&&BigInt(r.bound)>D)D=BigInt(r.bound);if(2n*(S-p)>D)D=2n*(S-p);
return {L,states:states.length,edges:edges.length,seam:edges.filter(e=>e[2]===L-1).length,idealCross:images.length,blockP:hi.toString(),priorFails:!test(hi-1n),base:base.toString(),results,p:p.toString(),mean:D.toString(),bondFraction:down(D,BigInt(L)).toString(),occupiedPairCount:down(D,2n).toString()};});
}
const fs=require('node:fs'), crypto=require('node:crypto');
function read(s){const b=fs.readFileSync(s+'.json');if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==s)throw Error('blob hash '+s);return JSON.parse(b)}
const ix=read('8875a8a14e9e2edf637c9caa79c3f74fde5dbdec'), old68=read('15862bf3cc5b0e115199963444cadf6532f845c3'), old16=read('71155852c3d86170dadeefd5b241761e84199a67');
const cs=[...ix.flatMap(x=>[...x.donorQ,...x.delta,...x.rows.flatMap(r=>r.q)]),...old16.q,...old16.edges], chunks={};for(let c of cs)chunks[c.sha]=read(c.sha);
console.log(JSON.stringify(independent(ix,chunks,old68,old16),null,2));
