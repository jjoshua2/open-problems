function auditSeed(seed,expected,old){
let j=seed.j,pc=x=>{let r=0;while(x){x&=x-1;r++}return r},assert=(x,m)=>{if(!x)throw Error(m)},q=new Map,rank=Array.from({length:1024},(_,x)=>x).filter(x=>pc(x)===5);
assert(rank.length===252&&seed.q.length===252&&seed.q.every(Number.isSafeInteger),'q');rank.forEach((s,i)=>q.set(s,BigInt(seed.q[i])));for(let [s,v]of q)assert(q.get(s^1023)===-v,'flip');
let left=[null],right=[null],coupling=[0];for(let [a,b,w]of [[9,0,10],[8,0,j],[9,1,j]])for(let k=0;k<3;k++){left.push([b,k]);right.push([a,k]);coupling.push(k===1?-w:w)}
let act=(v,p)=>{if(!p)return v;let [a,k]=p,r=new Map;for(let [m,x]of v){let b=(m>>a)&1;r.set(k===2?m:m^(1<<a),k!==0&&b?-x:x)}return r};
let edges=[];for(let a=0;a<10;a++)for(let d of [1,2])if(a+d<10)edges.push([a,a+d,d===1?10:j]);
let hact=v=>{let r=new Map;for(let [m,x]of v){let diag=0n;for(let [a,b,w]of edges){let diff=((m>>a)^(m>>b))&1;diag+=BigInt(diff?-w:w);if(diff){let s=m^(1<<a)^(1<<b);r.set(s,(r.get(s)||0n)+BigInt(2*w)*x)}}r.set(m,(r.get(m)||0n)+diag*x)}return r};
let vs=Array.from({length:100},(_,i)=>act(act(q,left[Math.floor(i/10)]),right[i%10])),hv=vs.map(hact),rv=right.slice(1).map(p=>vs.map(v=>act(v,p))),lv=left.slice(1).map(p=>vs.map(v=>act(v,p)));
let dot=(v,w)=>{let s=0n;for(let [m,x]of v){let y=w.get(m);if(y)s+=x*y}return s};
let matrix=op=>Array.from({length:10000},(_,i)=>{let x=Math.floor(i/100),y=i%100,a=Math.floor(x/10),b=x%10,c=Math.floor(y/10),d=y%10;return dot(vs[10*a+c],op[10*b+d])});
let G=matrix(vs),H=matrix(hv),R=rv.map(matrix),L=lv.map(matrix),N=dot(q,q),E=dot(q,hact(q));assert(String(N)===old.rows.find(x=>x.j===j).norm&&String(E)===old.rows.find(x=>x.j===j).H,'prior seed');
let weighted=(v,w)=>v.map((x,i)=>x*w[Math.floor(i/100)]); // incoming weight, alternative to author's outgoing
let product=(a,b)=>{let c=Array(10000).fill(0n),rows=Array.from({length:100},(_,i)=>{let v=[];for(let k=0;k<100;k++)if(b[i*100+k])v.push([k,b[i*100+k]]);return v});for(let i=0;i<100;i++)for(let k=0;k<100;k++)if(a[100*i+k])for(let [l,v]of rows[k])c[100*i+l]+=a[100*i+k]*v;return c},tr=(a,b)=>{let s=0n;for(let i=0;i<100;i++)for(let k=0;k<100;k++)s+=a[i*100+k]*b[k*100+i];return s},power=(a,n)=>{let b=Array.from({length:10000},(_,i)=>i%101===0?1n:0n);for(let k=0;k<n;k++)b=product(b,a);return b},gcd=(a,b)=>{if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a},frac=(a,b)=>{let g=gcd(a,b);return [String(a/g),String(b/g)]},ceil=(a,b)=>String(a>=0n?(a*10n**12n+b-1n)/b:a*10n**12n/b)+'/1000000000000',cmp=(a,b)=>BigInt(a[0])*BigInt(b[1])-BigInt(a[1])*BigInt(b[0]);
let rows=[],id=Array.from({length:100},(_,i)=>i===0?1n:0n);
for(let d of [40,60,80,100,120,160,240]){
let coeff=coupling.map((w,i)=>BigInt(i?-w:d)),w=Array.from({length:100},(_,i)=>coeff[Math.floor(i/10)]*coeff[i%10]),T=weighted(G,w),T0=weighted(G,id),HT=weighted(H,w),H0=weighted(H,id),RT=R.map(a=>weighted(a,w)),LT=L.map(a=>weighted(a,w)),R0=R.map(a=>weighted(a,id)),L0=L.map(a=>weighted(a,id));
let P8=power(T,8),P9=product(P8,T),n=tr(T,P9),h=tr(HT,P9),parts=RT.map((a,i)=>BigInt(coupling[i+1])*tr(product(a,LT[i]),P8)),c=parts.reduce((s,x)=>s+x,0n);
let C=product(T,T0),D=product(T0,T),C4=power(C,4),D4=power(D,4),na=tr(C,C4),ha=tr(product(HT,T0),C4)+tr(product(T,H0),C4),ca=0n,cb=0n;
for(let i=0;i<9;i++){ca+=BigInt(coupling[i+1])*tr(product(RT[i],L0[i]),C4);cb+=BigInt(coupling[i+1])*tr(product(R0[i],LT[i]),D4)}assert(ca===0n||cb===0n,'zero alternate crossing'); // identical physical parity check: incoming-weight changes which seam filter corresponds
for(let [alt,n0,h0,c0,div]of [[false,n,h,c,400n],[true,na,ha,ca+cb,800n]]){let r=(alt?expected.alternate:expected.rays).find(x=>x.d===d);assert(n0>0n&&String(n0)===r.norm&&String(h0)===r.internalNumerator&&String(c0)===r.crossNumerator,'exact norm or numerator '+j+' '+d+' '+alt);let site=frac(h0+c0,div*n0),raw=frac((h0+c0)*400n,div*n0);assert(cmp(site,r.site)===0n&&cmp(raw,r.raw)===0n&&ceil(h0+c0,div*n0)===r.siteUpper&&ceil((h0+c0)*400n,div*n0)===r.rawUpper,'endpoints');rows.push({d,alt,site,raw,siteUpper:r.siteUpper,rawUpper:r.rawUpper,strict:cmp(site,expected.prior??expected._prior)<0n})}
}
return {j,norm:String(N),local:String(E),nonzero:G.filter(x=>x!==0n).length,rows};
}