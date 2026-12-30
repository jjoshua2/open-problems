// Node standalone: node verify.js <prior-spectrum-dir>
const assert=(v,m)=>{if(!v)throw Error(m)};
const pc=v=>{let n=0;while(v){v&=v-1;n++}return n};
const bi=BigInt, D=10000000000n;
const min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
function fmt(n){ // exact raw tick /4D physical decimal, 12 digits (4D divides 10^12)
  const x=n*25n, sg=x<0n?'-':'', a=(x<0n?-x:x).toString().padStart(13,'0');return sg+a.slice(0,-12)+'.'+a.slice(-12);
}
function audit(kind,rec,groups,source){
const {geometry:s,levels}=rec, es=s.edges, N=24;
assert(source.model==='Kitaev'&&source.n_sites===24&&source.boundary==='P'&&source.params.K===-1&&source.params.J===0&&source.params.Gamma===0,'actual model');
assert(source.instance_id==='Kitaev/'+(kind==='rect'?'honeycomb-3x4':'honeycomb-hex24')+'_24_P_K-1','instance');
const mod=(x,m)=>(x%m+m)%m;
const same=(a,b)=>kind==='rect'?mod(a[0]-b[0],3)===0&&mod(a[1]-b[1],4)===0:mod(4*(a[0]-b[0])+2*(a[1]-b[1]),12)===0&&mod(-2*(a[0]-b[0])+2*(a[1]-b[1]),12)===0;
const at=(x,y)=>s.cells.findIndex(c=>same(c,[x,y]));
assert(s.cells.length===12&&s.cells.every((a,i)=>s.cells.every((b,j)=>i===j||!same(a,b))),'cell representatives');
for(let [i,[x,y]] of s.cells.entries())for(let [col,dx,dy]of [[0,-1,0],[1,0,-1],[2,0,0]]){let e=es[3*i+col];assert(e.id===3*i+col&&e.a===i&&e.b===12+at(x+dx,y+dy)&&e.col===col&&e.i===i&&e.j===e.b-12,'colored geometry')}
assert(es.length===36&&s.tree.length===23&&s.chords.length===13&&new Set([...s.tree,...s.chords]).size===36,'tree/chord partition');
let adj=Array.from({length:N},()=>[]), seen=new Set([0]), q=[0]; for(let id of s.tree){const {a,b}=es[id];adj[a].push([b,id]);adj[b].push([a,id])}for(let a of q)for(let [b]of adj[a])if(!seen.has(b)){seen.add(b);q.push(b)}assert(q.length===N,'tree connected');
let eByPair=(a,b)=>es.find(e=>e.i===a&&e.j===b).id, expect=s.cells.map(([x,y])=>{let a=at(x,y),c=at(x+1,y),e=at(x+1,y-1),f=at(x,y-1);return [[a,a],[c,a],[c,e],[e,e],[e,f],[a,f]].map(([i,j])=>eByPair(i,j)).sort((a,b)=>a-b).join()});
assert(new Set(expect).size===12&&s.loops.length===12&&s.loops.every(l=>expect.includes(l.slice().sort((a,b)=>a-b).join())),'faces');
let incidence=es.map(e=>s.loops.reduce((m,l,i)=>m^(l.includes(e.id)?1<<i:0),0));assert(incidence.every(i=>pc(i)===2),'two distinct faces');
let color=Array.from({length:N},()=>Array(3));for(let e of es){assert(color[e.a][e.col]===undefined&&color[e.b][e.col]===undefined,'each color once');color[e.a][e.col]=e.id;color[e.b][e.col]=e.id}
const overlap=(a,b)=>a.filter(i=>b.includes(i)).length, // Clifford even monomials commute iff intersection even
  spin=(i,c)=>[4*i+c,4*i+3], u=e=>[4*e.a+e.col,4*e.b+e.col], gauge=i=>[4*i,4*i+1,4*i+2,4*i+3];
let commChecks=0,physChecks=0;for(let i=0;i<N;i++)for(let c=0;c<3;c++){for(let e of es){assert((overlap(spin(i,c),u(e))%2===1)===(e.id===color[i][c]),'one-link spin flip');commChecks++}for(let j=0;j<N;j++){assert(overlap(spin(i,c),gauge(j))%2===0,'physical spin gauge invariant');physChecks++}}
const bit=id=>{let j=s.chords.indexOf(id);return j<0?0:1<<j};const fmask=s.loops.map(l=>l.reduce((m,id)=>m^bit(id),0));const flux=mask=>fmask.reduce((v,f,i)=>v^((pc(mask&f)%2)<<i),0);
let perm=es.flatMap(e=>u(e)).concat(Array.from({length:12},(_,i)=>[4*i+3,4*(12+i)+3]).flat());let inv=perm.reduce((v,x,i)=>v+perm.slice(i+1).filter(y=>y<x).length,0);assert(new Set(perm).size===96&&inv===s.inv&&(-1)**inv===s.geomSign,'global D sign');
let table=Array(8192).fill(null), grpInfo=[];
for(let [gi,g]of groups.entries()){let roots=g.clusters, n=roots.reduce((a,r)=>a+Number(r.mult),0), nullity=roots.reduce((a,r)=>a+(r.shi==='0'?Number(r.mult):0),0);
assert(n===12&&nullity===g.nullity&&roots.every((r,i)=>bi(r.slo)>=0n&&bi(r.slo)<=bi(r.shi)&&(!i||bi(roots[i-1].shi)<bi(r.slo))),'archived singular root ordering');
let sumlo=roots.reduce((a,r)=>a+bi(r.mult)*bi(r.slo),0n), sumhi=roots.reduce((a,r)=>a+bi(r.mult)*bi(r.shi),0n),cost=g.parity===-1?2n:0n;
assert(nullity?g.parity===2:g.parity===1||g.parity===-1,'physical parity label');
let low=-sumhi+cost*bi(roots[0].slo),high=-sumlo+cost*bi(roots[0].shi);grpInfo.push({gi,low,high});
for(let z of g.classes){assert(z.mask>=0&&z.mask<8192&&table[z.mask]===null&&flux(z.mask)===z.flux,'full class partition and flux');assert(bi(z.det)**2n===bi(g.poly.at(-1)),'det squared group identity');
if(z.det!==0)assert(s.geomSign*(-1)**pc(z.mask)*Math.sign(z.det)===g.parity,'physical class parity');else assert(g.parity===2,'zero parity');
table[z.mask]={...z,gi,low,high}}}
assert(table.every(Boolean)&&groups.length===(kind==='rect'?447:124),'complete classes');
let ground=levels.ground.c.flatMap(z=>z.classes),first=levels.first.c.flatMap(z=>z.classes);
assert(ground.map(z=>z.mask).sort((a,b)=>a-b).join()=== (kind==='rect'?'5002':'860,2110,2914'),'ground list');
assert(first.every(z=>pc(z.flux)===(kind==='rect'?0:4))&&ground.every(z=>z.flux===0)&&ground.every(z=>table[z.mask].low===bi(levels.ground.lo)&&table[z.mask].high===bi(levels.ground.hi)),'prior ground/first classes');
const regU=kind==='rect'?-190917853210n:-190571934340n, regL=kind==='rect'?-190917853230n:-190571934350n;
const qr=kind==='rect'?[-1343464957244897n,70368744177664n,-2686929914489791n,140737488355328n]:[-2682061539110821n,140737488355328n,-83814423097213n,4398046511104n];
// Strongest independently audited prior dyadic endpoints, directed to common archived 1e-10 raw tick:
const L=(qr[0]*D-qr[1]+1n)/qr[1],U=qr[2]*D/qr[3];
assert(L*qr[1]<=qr[0]*D&&U*qr[3]>=qr[2]*D&&regL<=L&&U<=regU,'directed strongest prior');
assert(U<=bi(levels.ground.hi)&&L>=bi(levels.ground.lo),'stronger earlier ground interval');
const E1lo=bi(levels.first.lo),E1hi=bi(levels.first.hi),genericGap=E1hi-L, oldGapUpper=bi(levels.first.hi)-bi(levels.ground.lo);
const generic2=min(table.filter(z=>pc(z.flux)===2).map(z=>z.low)), match2=generic2-U;
function sign(mask,id){return (mask&bit(id))?-1:1}
const rows=[];for(let g of ground)for(let e of es){let changed=es.map(f=>sign(g.mask,f.id)*(f.id===e.id?-1:1));
let rho=Array(N).fill(0);rho[0]=1;for(let a of q)for(let [b,id]of adj[a])if(!rho[b])rho[b]=rho[a]*changed[id];
assert(rho.every(x=>x===1||x===-1),'full regauge');let after=es.map(f=>rho[f.a]*changed[f.id]*rho[f.b]);assert(s.tree.every(id=>after[id]===1),'tree restored');let dest=s.chords.reduce((m,id,j)=>m^((after[id]===-1?1:0)<<j),0);
let z=table[dest];assert(z.flux===(g.flux^incidence[e.id])&&pc(z.flux)===2&&dest!==g.mask&&!first.some(f=>f.mask===dest),'two-vortex only');
rows.push({ground:g.mask,edge:e.id,endpoints:[e.a,e.b],color:e.col,vertexGaugeMask:rho.reduce((v,x,i)=>v^((x===-1?1:0)<<i),0),dest,flux:z.flux,group:z.gi,rawLow:z.low.toString(),rawUpper:z.high.toString()})}
const pairs=es.map(e=>{let r=rows.filter(x=>x.edge===e.id), floor=min(r.map(x=>bi(x.rawLow)))-U;return {edge:e.id,endpoints:[e.a,e.b],color:e.col,gapRawTicks:floor.toString(),gapPhysical:fmt(floor),betterThanGeneric2:fmt(floor-match2)}});
assert(pairs.length===36&&rows.length===36*ground.length,'map cap');for(let e of es)assert(new Set(rows.filter(x=>x.edge===e.id).map(x=>x.dest)).size===ground.length,'injective fixed spin map');
const overall=min(pairs.map(x=>bi(x.gapRawTicks))),best=max(pairs.map(x=>bi(x.gapRawTicks)));
return {kind,classCount:table.length,groupCount:groups.length,groundMasks:ground.map(x=>x.mask),firstMasks:first.map(x=>x.mask),groundLowerRaw:L.toString(),groundUpperRaw:U.toString(),priorDyadicGround:qr.map(String),registeredGroundRaw:[regL.toString(),regU.toString()],registeredGroundControlGap:fmt(overall+U-regU),oldGapUpperRaw:oldGapUpper.toString(),oldGapUpperPhysical:fmt(oldGapUpper),genericGapUpperPhysical:fmt(genericGap),generic2ClassLowerRaw:generic2.toString(),generic2GapPhysical:fmt(match2),allSpinGapPhysical:fmt(overall),bestComponentGapPhysical:fmt(best),bestIncrementPhysical:fmt(best-match2),primaryPass:2n*overall>=3n*oldGapUpper,secondaryPass:best-match2>=200000000n,commChecks,physChecks,totalWeight:'1/4 for each normalized ground vector/density, no bright onset implied',mapRows:rows,componentPairs:pairs};
}
if(typeof module!=='undefined')module.exports={audit};
if(typeof require!=='undefined'&&require.main===module){const fs=require('fs'),p=require('path'),crypto=require('crypto'),dir=process.argv[2];const raw=f=>fs.readFileSync(p.join(dir,f)), hash=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');const mb=raw('author-manifest.json');assert(hash(mb)==='b6ef00541c0117f48244ba73e801471ed1ad2b58','immutable author manifest');const manifest=JSON.parse(mb);const read=f=>{const b=raw(f);assert(hash(b)===manifest.files[f],'immutable '+f);return JSON.parse(b)};for(const [f,sha] of [['INDEPENDENT_AUDIT.md','b2ab424dd275865b820370b6c3e9e6b85c17b089'],['prior-periodic-audit.md','cf4719b5f5f3f827b5911a08c183ce5360ace34e']])assert(hash(raw(f))===sha,'independent anchor '+f);let out=[];for(let kind of ['rect','hex']){const rec=read('Kitaev24_'+kind+'_first_excitation_receipt_20261227.json'),groups=Object.keys(manifest.files).filter(x=>x.startsWith('groups_'+kind)).sort().flatMap(x=>read(x).groups),src=read('honeycomb-'+(kind==='rect'?'3x4':'hex24')+'_24_P_K-1.source.json');out.push(audit(kind,rec,groups,src));}console.log(JSON.stringify(out,null,2));}
