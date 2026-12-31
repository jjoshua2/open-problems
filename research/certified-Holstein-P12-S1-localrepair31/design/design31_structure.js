'use strict';
const fs=require('fs'),crypto=require('crypto'),assert=require('assert/strict');
const {electronic,knotsCheck,tailCheck,decodePacked}=require('./inputs/verify.js');
const sha=b=>crypto.createHash('sha256').update(b).digest('hex');
const gitsha=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
function guard(){const avail=Number(fs.readFileSync('/proc/meminfo','utf8').match(/^MemAvailable:\s+(\d+)/m)[1]);if(avail<1048576||process.memoryUsage().rss>=1024**3||Date.now()-t0>880000)throw Error('resource guard: '+JSON.stringify({avail,rss:process.memoryUsage().rss,elapsed:Date.now()-t0}));}
const t0=Date.now(),S=10n**24n,D=10n**12n,G=10n**6n,EPS=10000000n,E=-10764619603198n,M=9,K=5005,N=220*K;
function json(p,x){}
function read(p){return fs.readFileSync('inputs/'+p);}
const source=read('source.json');assert.equal(gitsha(source),'2348c933659dca22ddc45a0504273705883df334');const so=JSON.parse(source);
assert(so.model==='Holstein'&&so.n_sites===12&&so.boundary==='P'&&so.params.t===1&&so.params.w===1&&so.params.g===1&&so.params.N_up===2&&so.params.N_dn===2&&so.params.spinless===false);
assert.equal(gitsha(read('verify.js')),'8d29fa40a652b4b10383880738f9a501ffeb6c2e');
assert.equal(gitsha(read('final-q-manifest.json')),'1da38ea683e0ff93898fda2b3992aa2440e57150');
const m=JSON.parse(read('final-q-manifest.json'));let s=m.chunks.map(c=>{let b=read(String(c.i).padStart(2,'0')+'.b64');assert.equal(b.length,c.chars);assert.equal(gitsha(b),c.sha);return b.toString('ascii')}).join('');
assert.equal(sha(fs.readFileSync('proof/INTEGRITY-AMENDMENT.md')),'3d627578436fa115d53754734d666276ad53c567585801815200d503e8c8f57d');
assert.equal(sha(s),m.base64SHA256);
const packed=Buffer.from(s,'base64');assert.equal(sha(packed),'6b2919c177a6795e2c90c48621e8ff4c9e74d81bf66382e1c1e470917fe20f31');
const canonical=decodePacked(s,m);
const actualCanonical=sha(JSON.stringify(canonical));
assert.equal(m.canonicalJSONSHA256,'56a54c7074272f7e1c1bfc801353a51dd000e2a29d63e0401f9b52e6f003d910');
assert.equal(actualCanonical,'33cf038abd1b1304c2c5e4d8a43dc4b9bc9ccbe3a650c9fb74fab22ab3be746a');
assert.notEqual(actualCanonical,m.canonicalJSONSHA256);
const retro=JSON.parse(fs.readFileSync('proof/retrospective-discrepancy.json'));
assert(retro.canonicalMetadataMismatch&&retro.all17ChunkGitHashesMatch&&retro.exactArchivedRowsAgree&&retro.canonicalActual===actualCanonical&&retro.canonicalExpected===m.canonicalJSONSHA256);
let prev=0,enc=[];for(let x of canonical){let d=x-prev,v=d<0?-2*d-1:2*d;prev=x;while(v>=128){enc.push((v%128)+128);v=Math.floor(v/128);}enc.push(v);}
assert(Buffer.from(enc).equals(packed));assert.equal(Math.min(...canonical.slice(0,10000))>=32,true);
json('amended-integrity.json',{reservation:'aec3f513025e9bed58ce088d3b96ad050ea312af',audit:'bd5a56245cdce5bb24d1bd4e10f6d92141362777fe9df73aa726319825cf9bf8',packedSHA256:sha(packed),rawBase64SHA256:sha(s),archivedDisputedCanonicalSHA256:m.canonicalJSONSHA256,freshActualCanonicalSHA256:actualCanonical,minimalReencodingMatches:true,exactArchivedRowsAgree:true});
const e=electronic(),knots=knotsCheck(e,JSON.parse(read('knots.json'))),tail=tailCheck(E,M,knots),z=BigInt(tail.zUpper);
assert.equal(e.physical,18240);assert.equal(e.wrap,1520);assert.equal(e.masks.length,220);assert.equal(e.edges.reduce((a,v)=>a+v.length,0),1520);
const archived=JSON.parse(read('final-rows.json'));assert.equal(archived.ts[1].E,String(E));assert.equal(archived.ts[1].z,String(z));
json('source-and-tail.json',{sourceGit:gitsha(source),manifestGit:gitsha(read('final-q-manifest.json')),archivedDisputedCanonicalSHA256:m.canonicalJSONSHA256,qCanonicalHash:actualCanonical,knots,tail,electronic:{physical:e.physical,wrap:e.wrap,recip:e.recip,reflect:e.reflectChecks,relativeMasks:e.masks.length,links:e.edges.reduce((a,v)=>a+v.length,0)}});
const powers=[1,11,121,1331,14641,161051],lists=[],map=new Map();
function rec(v,left){if(v.length===6){const key=v.reduce((s,x,i)=>s+x*powers[i],0);map.set(key,lists.length);lists.push({v,key,r:v.reduce((s,x)=>s+x,0)});return;}for(let i=0;i<=left;i++)rec(v.concat(i),left-i);}
rec([],M);assert.equal(lists.length,K);
const R=lists.map(({v})=>map.get(v.reduce((s,x,i)=>s+x*powers[(6-i)%6],0))),L=lists.map(({v})=>map.get(v.reduce((s,x,i)=>s+x*powers[(i+1)%6],0))),V=lists.map(({v})=>map.get(v.reduce((s,x,i)=>s+x*powers[(i+5)%6],0)));
const up=lists.map(({key,r})=>powers.map(p=>r<M?map.get(key+p):-1)),dn=lists.map(({key,v})=>powers.map((p,i)=>v[i]?map.get(key-p):-1));
const fact=[1n];for(let i=1;i<=M;i++)fact.push(fact.at(-1)*BigInt(i));const weight=lists.map(x=>x.v.reduce((p,n)=>p*fact[n],1n));
for(let k=0;k<K;k++){assert.equal(R[R[k]],k);assert.equal(L[V[k]],k);assert.equal(V[L[k]],k);assert.equal(weight[L[k]],weight[k]);assert.equal(weight[R[k]],weight[k]);for(let h=0;h<6;h++)if(up[k][h]>=0){let u=up[k][h];assert.equal(dn[u][h],k);assert.equal(weight[u],weight[k]*BigInt(lists[u].v[h]));}}
const Q=new Int32Array(N),canonIndices=[];let pos=0,rep=0,fixed=0,qmin=2**31-1,qmax=0;
for(let i=0;i<220;i++)if(i<=e.refl[i]){rep++;if(i===e.refl[i])fixed++;for(let k=0;k<K;k++){if(i===e.refl[i]&&k>R[k])continue;let q=canonical[pos++],a=i*K+k,b=e.refl[i]*K+R[k];assert(q>0&&q<2**31&&!Q[a]&&!Q[b]);Q[a]=Q[b]=q;canonIndices.push(a);qmin=Math.min(qmin,q);qmax=Math.max(qmax,q);}}
assert.equal(pos,551775);assert.equal(qmax,3533007);assert.equal(qmin,32);assert.equal(rep,115);assert.equal(fixed,10);
const reflected=i=>e.refl[Math.floor(i/K)]*K+R[i%K];
for(let i=0;i<N;i++)assert(Q[i]>0&&Q[i]===Q[reflected(i)]);
function isqrt(n){let x=n+1n,y=(x+n/x)/2n;while(y<x){x=y;y=(x+n/x)/2n;}return x;}
const src=e.masks.map(a=>{let w=Array(6).fill(0);for(let i=0;i<12;i++){let n=(a>>i&1)+(i===0?1:0);w[i%6]+=n*n}let v=w.map(x=>{let n=BigInt(x)*G*G;if(n===0n)return 0n;let q=isqrt(n);return q*q===n?q:q+1n});assert(v.reduce((s,q)=>s+q*q,0n)<=BigInt(4+2*(a&1))*G*G+EPS);return v.map(q=>S/G*q);});
const rankDiag=lists.map(x=>BigInt(x.r)*S-E*D);
const bd=e.masks.map(a=>z*(BigInt(4+2*(a&1))*D+EPS));
function row(i,k){const idx=i*K+k,obs=new Map([[idx,rankDiag[k]-(lists[k].r===M?bd[i]:0n)]]);function add(j,w){if(w!==0n)obs.set(j,(obs.get(j)||0n)+w);}
for(let [j,h] of e.edges[i])add(j*K+(h===0?k:h===1?L[k]:V[k]),-S);
for(let h=0;h<6;h++){if(up[k][h]>=0)add(i*K+up[k][h],-src[i][h]);if(dn[k][h]>=0)add(i*K+dn[k][h],-BigInt(lists[k].v[h])*src[i][h]);}
return obs;}
function fast(q,i,k){const off=i*K,k0=off+k,w=BigInt(q[k0]);let r=(rankDiag[k]-(lists[k].r===M?bd[i]:0n))*w;for(let [j,h]of e.edges[i])r-=S*BigInt(q[j*K+(h===0?k:h===1?L[k]:V[k])]);
for(let h=0;h<6;h++){let v=0n;if(up[k][h]>=0)v+=BigInt(q[off+up[k][h]]);if(dn[k][h]>=0)v+=BigInt(lists[k].v[h])*BigInt(q[off+dn[k][h]]);r-=src[i][h]*v;}return r;}
function exactRow(obs,q){let v=0n;for(let [j,b]of obs)v+=b*BigInt(q[j]);return v;}
const MASK=(1n<<64n)-1n;
function write128(buf,i,v){assert(v>=-(1n<<127n)&&v<(1n<<127n));buf.writeBigUInt64LE(v&MASK,i*16);buf.writeBigInt64LE(v>>64n,i*16+8);}
function read128(buf,i){return (buf.readBigInt64LE(i*16+8)<<64n)+buf.readBigUInt64LE(i*16);}
function sweep(q,name){
const bank=Buffer.alloc(N*16),bad=[],mins=[],t=Date.now();let minimum=null,arg=-1,bestRatio=null,bestRatioDen=null;
for(let i=0;i<220;i++){
let mn=null,ma=-1,badn=0;
for(let k=0;k<K;k++){const idx=i*K+k,v=fast(q,i,k);write128(bank,idx,v);if(v<=0n){bad.push(idx);badn++;}if(mn===null||v<mn){mn=v;ma=k;}if(minimum===null||v<minimum){minimum=v;arg=idx;}
if(bestRatio===null||v*bestRatioDen<bestRatio*BigInt(q[idx])){bestRatio=v;bestRatioDen=BigInt(q[idx]);}}
mins.push({i,bad:badn,min:mn,argmin:ma});
if(i%20===0)guard();}
fs.writeFileSync('proof/'+name+'-rows.i128le.bin',bank);json(name+'-summary.json',{name,n:N,bad,minimum,arg,ratio:[bestRatio,bestRatioDen],mins,bankSHA256:sha(bank),elapsedMs:Date.now()-t});return {bank,bad,minimum,arg};}

const old=JSON.parse(fs.readFileSync('proof/localized-preflight.json'));
const losses=JSON.parse(fs.readFileSync('proof/outside-losses.json'));
const bank=fs.readFileSync('proof/old-rows.i128le.bin');
assert.equal(sha(bank),JSON.parse(fs.readFileSync('proof/old-summary.json')).bankSHA256);
const oldJ=old.J.map(x=>x.idx),bad=losses.losses.filter(x=>BigInt(x.new)<=0n).map(x=>x.idx);
assert.deepEqual(bad,[210209,335334]);
const J=[...oldJ,...bad].sort((a,b)=>a-b),js=new Set(J),oldSet=new Set(oldJ);
const expanded=J.map(i=>{const r=row(Math.floor(i/K),i%K),diag=r.get(i);let off=0n;for(let [j,b]of r){if(i!==j){assert(b<=0n);if(js.has(j))off-=b;}}return {i,diag,off,DD:diag-off,reflect:reflected(i),r:read128(bank,i),q:Q[i],neighbors:[...r].filter(([j,b])=>j!==i&&b<0n&&js.has(j))};});
let outside=new Set();for(const i of J){assert(js.has(reflected(i)));for(const [j,b]of row(Math.floor(i/K),i%K))if(j!==i&&!js.has(j)&&b<0n)outside.add(j);}
const oldLoss=new Map(losses.losses.map(x=>[x.idx,x]));const affected=[...outside].sort((a,b)=>a-b).map(i=>({i,old:read128(bank,i),old29Post:oldLoss.get(i)?.new??String(read128(bank,i))}));
const info={status:'retrospective_structural_only_no_new_solve_or_increment',J,expanded,minimumDD:expanded.reduce((m,x)=>m===null||m>x.DD?x.DD:m,null),outsideCount:outside.size,newOutsideCount:affected.filter(x=>!oldLoss.has(x.i)).length,minimumOutsideOriginal:affected.reduce((m,x)=>m===null||m>x.old?x.old:m,null),minimumOutsidePostOld29:affected.reduce((m,x)=>m===null||m>BigInt(x.old29Post)?BigInt(x.old29Post):m,null),affected};
console.log(JSON.stringify(info,(_,v)=>typeof v==='bigint'?String(v):v,2));
