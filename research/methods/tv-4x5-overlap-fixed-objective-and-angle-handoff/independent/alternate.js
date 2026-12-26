function audit(A,C){
let assert=(v,m)=>{if(!v)throw Error(m)},pc=new Uint8Array(1<<20);for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
let masks=(S)=>S.reduce((a,i)=>a|(1<<i),0),full=pc.length-1;
let trans=(i,x,y,t)=>(((t?i%4:i>>2)+y)%8)*8+((t?i>>2:i%4)+x)%8;
let sum=new Map(),ks=new Set(),edges=new Set();
let key=(h,z)=>h.slice().sort((a,b)=>a-b).join(',')+';'+z.slice().sort((a,b)=>a-b).join(',');
for(let [k,h,z,c] of A.coeff){assert(Number.isSafeInteger(c)&&z.every(i=>i>=0&&i<16)&&new Set(z).size===z.length&&z.length%2===0,'Z support');assert(k==='Z'?h.length===0&&[2,4].includes(z.length):k==='K'&&h.length===2&&[0,2].includes(z.length)&&h.every(i=>!z.includes(i))&&Math.abs(h[0]%4-h[1]%4)+Math.abs((h[0]>>2)-(h[1]>>2))===1,'K support');
if(k==='K')ks.add(h.join(','));
for(let t=0;t<2;t++)for(let y=0;y<8;y++)for(let x=0;x<8;x++){let H=h.map(i=>trans(i,x,y,t)),Z=z.map(i=>trans(i,x,y,t));let s=key(H,Z);sum.set(s,(sum.get(s)||0)+c);}}
for(let y=0;y<8;y++)for(let x=0;x<8;x++){let a=8*y+x;for(let b of [8*y+(x+1)%8,8*((y+1)%8)+x]){edges.add(key([a,b],[]));assert(sum.get(key([a,b],[]))===4*A.q*A.Q,'K cover');assert(sum.get(key([],[a,b]))===A.V*A.q*A.Q,'ZZ cover');sum.delete(key([a,b],[]));sum.delete(key([],[a,b]));}}
assert([...sum.values()].every(x=>x===0),'null gauge');assert(ks.size===24&&edges.size===128,'geometry');let union=new Set([...ks,...[...ks].map(s=>s.split(',').map(x=>+x+4).join(','))]);assert(union.size===31,'union edges');
let coeff=new Float64Array(1<<20),seen=new Uint8Array(1<<20);
function reflect(m,axis){let n=0,inversions=0,prev=[];for(let i=19;i>=0;i--)if(m&(1<<i)){let j=axis===0?i^3:4*(4-(i>>2))+i%4;for(let k of prev)inversions+=k<j;prev.push(j);n|=1<<j;}return [n,(-1)**inversions]}
function orbit(m){let out=[[m,1]];for(let a=0;a<3;a++){let next=out.map(([n,s])=>{if(a===2)return [full^n,s*(-1)**pc[n&0x0f0f0]];let [v,e]=reflect(n,a);return [v,s*e*(a===0?-1:1)]});out.push(...next)}return out;}
let reps=0,allReps=0,zeroForced=0,nonzero=0,maxQ=0,rawN=0n;
for(let [m,c] of C){assert(pc[m]===10&&Number.isSafeInteger(c)&&c!==0&&!seen[m],'q input');let o=orbit(m);assert(o.every(([n])=>n>=m),'canonical');for(let [n,s]of o){if(seen[n])assert(coeff[n]===s*c,'stabilizer');else{seen[n]=1;coeff[n]=s*c;nonzero++;rawN+=BigInt(c)**2n;}}maxQ=Math.max(maxQ,Math.abs(c));reps++;}
for(let m=0;m<pc.length;m++)if(pc[m]===10){let o=orbit(m);if(o.some(([n])=>n<m))continue;allReps++;if(o.some(([n,s])=>n===m&&s===-1)){zeroForced++;assert(!coeff[m],'forced zero')}if(seen[m])assert(o.every(([n,s])=>coeff[n]===coeff[m]*s),'orbit control')}
let transforms=new Map();for(let [k,h,z,c] of A.coeff){let s=h.join(',');if(!transforms.has(s))transforms.set(s,{h,f:new Int32Array(1<<16),bound:0});let d=transforms.get(s);d.f[masks(z)]+=c;d.bound+=Math.abs(c);}
for(let d of transforms.values()){assert(d.bound<2**31,'exact int');for(let bit=1;bit<65536;bit*=2)for(let i=0;i<65536;i+=2*bit)for(let j=i;j<i+bit;j++){let a=d.f[j],b=d.f[j+bit];d.f[j]=a+b;d.f[j+bit]=a-b}}
let H=[0n,0n],N=0n,counts=[0,0],diag=transforms.get('').f;transforms.delete('');
for(let n=0;n<pc.length;n++){let c=coeff[n];if(!c)continue;let q=BigInt(c),q2=q*q;N+=q2;for(let off=0;off<2;off++){let loc=(n>>>(4*off))&65535;H[off]+=q2*BigInt(diag[loc]);for(let d of transforms.values()){let [i,j]=d.h; // one direction only; spectator coefficient independent of two endpoints.
if(!(loc&(1<<i))||(loc&(1<<j)))continue;
let u=n^((1<<(i+off*4))|(1<<(j+off*4))),v=coeff[u],f=d.f[loc];if(!v||!f)continue;
let between=(1<<j)-(1<<(i+1));assert(i<j,'h order');let sig=(pc[loc&between]&1)?1:-1;H[off]+=2n*q*BigInt(v)*BigInt(f*sig);counts[off]+=2;}}}
assert(N===rawN,'norm');
let total=H[0]+H[1],den=9600000n*N,num=den+total;let scale=10n**12n;let up=num*scale/den+((num*scale)%den>0n?1n:0n);
let B=n=>A.B[Math.min(n,16-n)],rank=[];for(let n=0;n<=20;n++){let best=Infinity,w;for(let h=0;h<=4;h++)for(let t=0;t<=4;t++){let m=n-h-t;if(m<0||m>12)continue;let b=B(n-t)+B(n-h);if(b<best){best=b;w=[h,m,t]}}rank.push({n,best,gap:best-2*A.B[8],material:best-2*A.B[8]>=9600})}
return {terms:A.coeff.length,physicalEdges:edges.size,patchEdges:ks.size,unionEdges:union.size,N:String(N),H:String(total),H0:String(H[0]),H1:String(H[1]),counts,support:nonzero,reps,allReps,zeroForced,maxQ,siteUp12:String(up),rank};}
function controls(A){
let key=(k,h,z)=>k+':'+h.slice().sort((a,b)=>a-b).join(',')+':'+z.slice().sort((a,b)=>a-b).join(','),table=new Map(A.coeff.map(([k,h,z,c])=>[key(k,h,z),c]));if(table.size!==A.coeff.length)throw Error('duplicate');
for(let [k,h,z,c]of A.coeff)for(let f of [i=>i^3,i=>12-(i&12)+(i&3),i=>4*(i%4)+(i>>2)])if(table.get(key(k,h.map(f),z.map(f)))!==c)throw Error('local symmetry');
let parity=(m)=>{let s=1;while(m){s=-s;m&=m-1}return s},ph=m=>parity(m&0xf0f0),nn=0;
for(let m=0;m<65536;m++)for(let i=0;i<16;i++)for(let j of [i%4<3?i+1:-1,i<12?i+4:-1])if(j>=0&&((m>>i&1)!==(m>>j&1))){let d=(1<<i)|(1<<j),u=m^d,b=(1<<j)-(1<<(i+1));if(ph(m)*ph(u)*parity((65535^m)&b)!==parity(m&b))throw Error('PH CAR');nn++;}
let C=[[1,0],[0,1]],G=[[2,0],[0,2]],M=[[2,-1,0],[-1,1,-1],[0,-1,2]]; // n=1 or n=2, 2(A0+A1−1/2)
let det=X=>X.length===1?X[0][0]:X[0].reduce((s,v,j)=>s+(-1)**j*v*det(X.slice(1).map(r=>r.filter((_,k)=>k!==j))),0);let minors=[];for(let m=1;m<8;m++){let I=[0,1,2].filter(i=>m>>i&1);minors.push(det(I.map(i=>I.map(j=>M[i][j]))))};if(minors.some(x=>x<0))throw Error('toy PSD');let nullvec=[1,2,1];if(!M.every(r=>r.reduce((s,x,i)=>s+x*nullvec[i],0)===0))throw Error('toy');
return {localSymmetries:3,PHdirected:nn,toyM:M,toyPrincipalMinors:minors,toyNull:nullvec,emptyRanksM:3,toyGram:G,toyCross:C,badC:'c=1/3 gives 4/9−1=−5/9',identicalProjection:'c=1 no gain'};
}
function combinedEdges(A){let M=new Map;for(let [k,h,z,c] of A.coeff)if(k==='K')for(let off=0;off<2;off++){let s=h.map(i=>i+4*off).join(',');if(!M.has(s))M.set(s,{e:h.map(i=>i+4*off),terms:[]});M.get(s).terms.push([z.reduce((a,i)=>a|(1<<(i+4*off)),0),c]);}let count=0,tot=0,pc=new Uint8Array(1<<20);for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);for(let n=0;n<pc.length;n++)if(pc[n]===10){tot++;for(let {e:[i,j],terms}of M.values())if((n>>i&1)!==(n>>j&1)){let c=0;for(let [z,w]of terms)c+=pc[n&z]%2?-w:w;if(c)count++}}return {count,tot};}
