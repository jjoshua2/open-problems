
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict'),crypto=require('node:crypto');
const read=n=>fs.readFileSync(path.join(__dirname,n)),json=n=>JSON.parse(read(n));
const rows=[json('rows04.json'),json('rows06.json')],expected=json('independent-receipts.json');
for(let [file,sha,j]of [['source04.json','7f6d69d26221c12676462d864f4a884d783a9930',0.4],['source06.json','4fe5827d2e6a74d86dbe681bd7d6deb271faffe9',0.6]]){let b=read(file);assert.equal(crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex'),sha);let x=JSON.parse(b);assert.equal(x.model,'J1J2');assert.equal(x.lattice,'square');assert.equal(x.n_sites,16);assert.equal(x.boundary,'P');assert.equal(x.params.J2,j)}

function j1j2Setup(){
const N=16,MASK=65535,U=Array.from({length:65536},(_,i)=>i).filter(x=>{let n=0;for(let z=x;z;z&=z-1)n++;return n===8});
const bit=(x,y)=>1<<((x&3)+4*(y&3)),maps={};
function make(name,f){let p=[];for(let y=0;y<4;y++)for(let x=0;x<4;x++){let [a,b]=f(x,y);p.push(bit(a,b))}maps[name]=new Uint16Array(65536);for(let z=1;z<65536;z++){let low=z&-z,i=31-Math.clz32(low);maps[name][z]=maps[name][z^low]|p[i]}}
make("tx",(x,y)=>[x+1,y]);make("ty",(x,y)=>[x,y+1]);make("rx",(x,y)=>[-x,y]);make("ry",(x,y)=>[x,-y]);make("diag",(x,y)=>[y,x]);make("rot",(x,y)=>[-y,x]);maps.flip=new Uint16Array(65536);for(let i=0;i<65536;i++)maps.flip[i]=i^MASK;
let edges=[];for(let y=0;y<4;y++)for(let x=0;x<4;x++)for(let [dx,dy,w]of [[1,0,0],[0,1,0],[1,1,1],[1,-1,1]]){let a=bit(x,y),b=bit(x+dx,y+dy);edges.push({a,b,m:a|b,w})}if(new Set(edges.map(x=>x.m)).size!==64)throw Error('bonds');
function project(kx,ky,chars={}){
 let gens=[["tx",kx],["ty",ky],...Object.entries(chars).map(([a,s])=>[a,s===1?0:2])];let seen=new Uint8Array(65536),ind=new Int32Array(65536).fill(-1),phase=new Int8Array(65536).fill(-1),rows=[],sizes=[],rejected=0;
 for(let m of U){if(seen[m])continue;let queue=[m],ph=new Map([[m,0]]),bad=false;for(let i=0;i<queue.length;i++){let z=queue[i],v=ph.get(z);for(let [g,c]of gens){let t=maps[g][z],w=(v+c)&3;if(ph.has(t)){if(ph.get(t)!==w)bad=true}else{ph.set(t,w);queue.push(t)}}}
 for(let z of queue)seen[z]=1;if(bad){rejected+=queue.length;continue}let i=rows.length;rows.push(m);sizes.push(queue.length);for(let z of queue){ind[z]=i;phase[z]=ph.get(z)}}
 return {rows,sizes,ind,phase,rejected,gens};
}
function ham(block,j2){
 const {rows,sizes,ind,phase}=block,M=[];for(let i=0;i<rows.length;i++){let m=rows[i],rec=new Map;function add(j,x,y){let a=rec.get(j)||[0,0];a[0]+=x;a[1]+=y;rec.set(j,a)}
 let d=0;for(let e of edges){let c=e.w?j2:5,op=Boolean(m&e.a)!==Boolean(m&e.b);d+=op?-c:c;if(op){let z=m^e.m,j=ind[z];if(j<0)continue;let p=phase[z],v=2*c;add(j,p%2===0?(p===0?v:-v):0,p%2===1?(p===1?v:-v):0)}}add(i,d,0);M.push(rec)}
 for(let i=0;i<M.length;i++)for(let [j,[a,b]]of M[i]){let [c,d]=M[j].get(i)||[0,0];if(a*sizes[i]!==c*sizes[j]||b*sizes[i]!==-d*sizes[j])throw Error('weighted H hermiticity')}return M
}
return {U,maps,edges,project,ham}}


function allBlocks(s){let K=[0,1,2,5,6,10],ops=[["rx","ry"],["ry"],["rx","ry"],["diag"],["rx"],["rx","ry"]],data=[],dim=0,orbitCheck=[]; 
for(let kk=0;kk<K.length;kk++){let k=K[kk],kx=k&3,ky=k>>2,mom=new Set;for(let sw=0;sw<2;sw++)for(let sx of [-1,1])for(let sy of [-1,1])mom.add(((sx*(sw?ky:kx))&3)+4*((sy*(sw?kx:ky))&3));for(let j=0;j<2;j++)for(let r=0;r<1<<ops[kk].length;r++){let chars={flip:j? -1:1};for(let a=0;a<ops[kk].length;a++)chars[ops[kk][a]]=r>>a&1?-1:1;let p=s.project(kx,ky,chars);p.k=k;p.f=j;p.r=r;p.star=mom.size;dim+=p.rows.length*p.star;data.push(p)}}
if(dim!==s.U.length||data.length!==36)throw Error('dimension');
let allMom=new Set;for(let k of K){let kx=k&3,ky=k>>2;for(let sw=0;sw<2;sw++)for(let sx of [-1,1])for(let sy of [-1,1])allMom.add(((sx*(sw?ky:kx))&3)+4*((sy*(sw?kx:ky))&3))}if(allMom.size!==16)throw Error('mom');
let nn=new Set(s.edges.filter(x=>!x.w).map(x=>x.m)),dd=new Set(s.edges.filter(x=>x.w).map(x=>x.m)),symChecks=0;for(let [name,m]of Object.entries(s.maps))if(name!=="flip")for(let e of s.edges){if(!(e.w?dd:nn).has(m[e.m]))throw Error('bond symmetry '+name);symChecks++}
return{data,dim,symChecks}}
function literalSpin(s,p,sp){
 let q=sp.q.map(BigInt),amp=new Map;for(let m of s.U){let i=p.ind[m],h=p.phase[m];if(i>=0){if(h%2)throw Error('complex q');amp.set(m,h===0?q[i]:-q[i])}}
 let parity=0,cas=0,diag=0,norm=0n;const v=m=>amp.get(m)??0n;for(let m of s.U){let z=v(m),t=v(s.maps.diag[m]);if(z){let sign=t===z?1:t===-z?-1:0;if(!sign||parity&&parity!==sign)throw Error('exchange parity');parity=sign}if(t!==BigInt(parity||1)*z&&z===0n)throw Error('outside symmetry');let x=8n*z;for(let a=0;a<16;a++)if(m>>a&1)for(let b=0;b<16;b++)if(!(m>>b&1))x+=v(m^(1<<a)^(1<<b));if(x!==BigInt(sp.S*(sp.S+1))*z)throw Error('Casimir');cas++;norm+=z*z}
 return{S:sp.S,parity,cas,norm:String(norm),support:amp.size}}
function inner(p,M,q,r){q=q.map(BigInt);r=r.map(BigInt);let Z=0n,H=0n,I=0n;for(let i=0;i<p.rows.length;i++){let w=BigInt(p.sizes[i]);Z+=w*q[i]*r[i];for(let [j,[a,b]]of M[i]){H+=w*BigInt(a)*q[i]*r[j];I+=w*BigInt(b)*q[i]*r[j]}}if(I)throw Error('complex inner');return[Z,H]}
function qAudit(rows){let s=j1j2Setup(),{data,dim,symChecks}=allBlocks(s),res=[];for(let R of rows){let j=R.v===.4?2:3,M0=s.ham(data[0],j),M1=R.win===0?M0:s.ham(data[R.win],j),g=literalSpin(s,data[0],R.spin.g),w=literalSpin(s,data[R.win],R.spin.w),G=inner(data[0],M0,R.spin.g.q,R.spin.g.q),W=inner(data[R.win],M1,R.spin.w.q,R.spin.w.q),cross=R.win===0?inner(data[0],M0,R.spin.g.q,R.spin.w.q):[0n,0n];res.push({v:R.v,g,w,G:G.map(String),W:W.map(String),cross:cross.map(String)})}
return {dim,symChecks,blocks:data.map(p=>({k:p.k,f:p.f,r:p.r,n:p.rows.length,star:p.star,orbitSizeSum:p.sizes.reduce((a,b)=>a+b,0)})),res}}


function peerPSD(p,M,cert,qs){
 const n=p.rows.length,m=cert.realDim,D=1000000n,T=20n,scale=2**34,base=2**18,S2=BigInt(scale)**2n,B=BigInt(base),abs=x=>x<0n?-x:x, gs=p.sizes.map(BigInt);
 if(cert.dim!==n||cert.k!==p.k||cert.f!==p.f||cert.r!==p.r||cert.rank!==qs.length||m!==n&&m!==2*n)throw Error('block metadata');
 qs=qs.map(q=>q.map(BigInt));let vs=qs.map(q=>q.map((z,i)=>z*gs[i])),norms=qs.map((q,h)=>q.reduce((s,z,i)=>s+z*vs[h][i],0n));let N=norms.reduce((s,z)=>s*z,1n),den=T*D*N,L0=BigInt(cert.l);
 let coeff=norms.map(x=>32n*T*D*(N/x));if(qs.length&&m!==n)throw Error('rank on complex');
 const num=(i,j)=>{let a=i%n,b=j%n,[x,y]=M[a].get(b)??[0,0];if(m===n&&y)throw Error('imag in real block');let c=(i<n)===(j<n)?x:i<n?-y:y,z=BigInt(c)*gs[a]*D*N;if(i===j)z-=L0*T*N*gs[a];for(let k=0;k<vs.length;k++)z+=coeff[k]*vs[k][a]*vs[k][b];return z};
 const A=Array.from({length:m},()=>new Float64Array(m)),L=Array.from({length:m},()=>new Float64Array(m));
 for(let i=0;i<m;i++)for(let j=0;j<=i;j++){let z=num(i,j);if(z!==num(j,i))throw Error('realification');A[i][j]=Number(z)/Number(den)-(i===j?0.0000005:0)}
 for(let i=0;i<m;i++)for(let j=0;j<=i;j++){let v=A[i][j];for(let k=0;k<j;k++)v-=L[i][k]*L[j][k];if(i===j){if(v<=0)throw Error('proposal not PD '+cert.i+' '+cert.label+' '+v);L[i][j]=Math.sqrt(v)}else L[i][j]=v/L[j][j]}
 const hi=Array.from({length:m},()=>new Int32Array(m)),lo=Array.from({length:m},()=>new Int32Array(m));let H=0,Q=0;
 for(let i=0;i<m;i++)for(let j=0;j<=i;j++){let z=Math.round(scale*L[i][j]);if(!Number.isSafeInteger(z))throw Error('quantization');let u=Math.trunc(z/base),v=z-u*base; // signed low limb, unlike author
 hi[i][j]=u;lo[i][j]=v;H=Math.max(H,Math.abs(u));Q=Math.max(Q,Math.abs(v))}
 if(m*H*H>=2**52||2*m*H*Q>=2**52||m*Q*Q>=2**52)throw Error('limb exactness');let diag=Array(m).fill(0n),r=Array(m).fill(0n),entry=0;
 for(let i=0;i<m;i++)for(let j=0;j<=i;j++){let h=0,l=0,c=0,hiI=hi[i],hiJ=hi[j],loI=lo[i],loJ=lo[j];for(let k=0;k<=j;k++){h+=hiI[k]*hiJ[k];c+=hiI[k]*loJ[k]+loI[k]*hiJ[k];l+=loI[k]*loJ[k]}if(!Number.isSafeInteger(h)||!Number.isSafeInteger(c)||!Number.isSafeInteger(l))throw Error('exact dot');let v=num(i,j)*S2-den*(BigInt(h)*B*B+BigInt(c)*B+BigInt(l));if(i===j)diag[i]=v;else{r[i]+=abs(v);r[j]+=abs(v)}entry++}
 let min=diag[0]-r[0];for(let i=1;i<m;i++)if(diag[i]-r[i]<min)min=diag[i]-r[i];if(min<=0n)throw Error('failed peer residual '+cert.i+':'+cert.label+' '+min);
 return {i:cert.i,k:p.k,f:p.f,r:p.r,label:cert.label,rank:qs.length,n,m,l:cert.l,entries:entry,minNum:String(min),minDen:String(den*S2),floor12:String(min*10n**12n/(den*S2)),maxHi:H,maxLo:Q}
}
function peerRun(R,notifyCb){let s=j1j2Setup(),{data}=allBlocks(s),j=R.v===.4?2:3,M=data.map(p=>s.ham(p,j)),out=[];for(let c of R.certs){let qs=[];if(c.rank===1)qs.push(c.i===R.ground?R.spin.g.q:R.spin.w.q);if(c.rank===2)qs=[R.spin.g.q,R.spin.w.q];let x=peerPSD(data[c.i],M[c.i],c,qs);out.push(x);if(notifyCb&&out.length%10===0)notifyCb({v:R.v,done:out.length})}return out}

const Q=qAudit(rows);assert.deepEqual(Q,expected.Q);
for(let i=0;i<rows.length;i++){let a=peerRun(rows[i]);assert.deepEqual(a,expected.psd[i]);console.log('PSD PASS '+rows[i].v+' '+a.length)}
function frac(s){return s.split('/').map(BigInt)}
const minus=(a,b)=>[a[0]*b[1]-b[0]*a[1],a[1]*b[1]],gcd=(a,b)=>{if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a},fmt=([a,b])=>{let g=gcd(a,b);return String(a/g)+'/'+String(b/g)},floor=(a,b)=>a/b-(a<0n&&a%b?1n:0n),tick=([a,b])=>[String(floor(a*10n**12n,b)),String(-floor(-a*10n**12n,b))];
let result=[];for(let i=0;i<rows.length;i++){let r=rows[i],a=Q.res[i],U0=[BigInt(a.G[1]),20n*BigInt(a.G[0])],U1=[BigInt(a.W[1]),20n*BigInt(a.W[0])],L0=frac(r.groundLower),L1=frac(r.firstLower),G=frac(r.gate);assert.equal(fmt(U0),r.groundUpper);assert.equal(fmt(U1),r.firstRayleigh);let gl=minus(L1,U0),gu=minus(U1,L0),margin=minus(G,U1),oldUpper=frac(r.firstUpper),oldMargin=minus(G,oldUpper);assert(i===0||a.cross.every(z=>z==='0')&&minus(U1,U0)[0]>0n);assert(gl[0]>0n&&minus(margin,[1n,1000n])[0]>0n&&minus([5n,100000n],minus(gu,gl))[0]>=0n);result.push({v:r.v,U0:fmt(U0),U1:fmt(U1),gapL:fmt(gl),gapU:fmt(gu),gapLTicks:tick(gl),gapUTicks:tick(gu),margin:fmt(margin),marginTicks:tick(margin),oldMarginTicks:tick(oldMargin),windowRemain:tick(minus(margin,[96n,100000n]))})}
assert.deepEqual(result,expected.scalar);console.log(JSON.stringify(result));
