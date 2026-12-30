const assert=(x,m)=>{if(!x)throw Error(m)},bi=BigInt,S=10n**12n;
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,Q=(a,b=1n)=>{a=bi(a);b=bi(b);if(b<0n){a=-a;b=-b}assert(b>0n,'den');let g=gcd(a,b);return[a/g,b/g]},parse=x=>Q(...x.split('/').map(bi)),add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>Q(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.map(String).join('/'),floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),lo=a=>String(floor(a[0]*S,a[1])),hi=a=>String(-floor(-a[0]*S,a[1])),min=(a,b)=>cmp(a,b)<=0n?a:b,max=(a,b)=>cmp(a,b)>=0n?a:b;
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
function evaluate(src,prior,neutral){
 assert(src.instance_id==='tV/square_16_P_5_1'&&src.model==='tV'&&src.lattice==='square'&&src.n_sites===16&&src.boundary==='P'&&src.params.Nf===5&&src.params.V===1,'literal actual source');
 // literal C4×C4 adjacency and Walsh eigenvectors by gray coordinates.
 let G=[0,1,3,2],lab=i=>G[i%4]|G[Math.floor(i/4)]<<2,adj=Array.from({length:16},()=>Array(16).fill(0)),edges=[];
 for(let i=0;i<16;i++){let x=i%4,y=Math.floor(i/4);for(let [X,Y]of [[(x+1)%4,y],[(x+3)%4,y],[x,(y+1)%4],[x,(y+3)%4]]){let j=X+4*Y;assert(adj[i][j]===0,'no duplicate');adj[i][j]=1;if(i<j)edges.push([i,j])}}
 assert(edges.length===32&&new Set(labArray()).size===16,'geometry');function labArray(){return Array.from({length:16},(_,i)=>lab(i))}
 for(let i=0;i<16;i++)for(let j=0;j<16;j++)assert(adj[i][j]===Number(pc(lab(i)^lab(j))===1),'Q4 isomorphism');
 const W=Array.from({length:16},(_,k)=>Array.from({length:16},(_,i)=>(pc(k&lab(i))%2?-1:1))),vals=Array.from({length:16},(_,k)=>-4+2*pc(k));
 let eigenChecks=0,orthChecks=0;for(let k=0;k<16;k++)for(let i=0;i<16;i++){assert(adj[i].reduce((a,v,j)=>a-v*W[k][j],0)===vals[k]*W[k][i],'exact onebody eig');eigenChecks++}for(let k=0;k<16;k++)for(let j=0;j<16;j++){assert(W[k].reduce((a,v,i)=>a+v*W[j][i],0)===(k===j?16:0),'orthogonal complete');orthChecks++}
 let sorted=vals.slice().sort((a,b)=>a-b),free=[Q(0)];for(let b of sorted)free.push(add(free.at(-1),Q(b)));
 assert(sorted.join()==='-4,-2,-2,-2,-2,0,0,0,0,0,0,2,2,2,2,4','free spectrum');
 // inherited adjacent audit positive residuals and entire sector counts.
 const multi=[1,4,6,4,1];let ch={};for(let k of [4,6]){let a=prior.PSD.filter(r=>r.k===k).sort((a,b)=>a.c-b.c);assert(a.length===5&&a.every((r,c)=>r.c===c&&bi(r.PSD.min)>0n&&bi(r.PSD.den)>0n),'prior full SPD');
 let dims=a.map(r=>r.n),full=dims.reduce((v,n,c)=>v+n*multi[c],0);assert(full===(k===4?1820:8008),'full prior rank census');ch[k]={dims,full,positiveMin:String(a.reduce((m,r)=>bi(r.PSD.min)<m?bi(r.PSD.min):m,bi(a[0].PSD.min)))}}
 const e4=Q(bi(prior.arithmetic.E4[0]),S),e6=Q(bi(prior.arithmetic.E6[0]),S);assert(str(e4)==='-9023/1000'&&str(e6)==='-227/25','prior floor');
 const n5=neutral.find(r=>r.V==='1'),upper=parse(n5.Utotal);assert(str(upper)==='-10240650501801530008/1000000000926645827'&&n5.q.length===273&&n5.norm==='1000000000926645827','frozen N5 U');
 const mu=[Q(-1),Q(-3,5)],gate=Q(1,50),rows=[];let newMin=null,oldMin=null;
 for(let N=0;N<=16;N++){if(N===5)continue;let old=free[N];if(N===4)old=max(old,e4);if(N===6)old=max(old,e6);let f=N===7?max(old,mul(Q(7,6),e6)):old;const endpoint=m=>{let d=sub(sub(f,upper),mul(Q(N-5),m)),c=sub(sub(old,upper),mul(Q(N-5),m));return {mu:str(m),newGap:str(d),newGapTicks:[lo(d),hi(d)],matchedGap:str(c),matchedGapTicks:[lo(c),hi(c)]}};
 let endpoints=mu.map(endpoint),dn=min(...endpoints.map(x=>parse(x.newGap))),co=min(...endpoints.map(x=>parse(x.matchedGap)));if(newMin===null||cmp(dn,newMin)<0)newMin=dn;if(oldMin===null||cmp(co,oldMin)<0)oldMin=co;
 rows.push({N,free:str(free[N]),matchedFloor:str(old),newFloor:str(f),endpoint:endpoints,minGap:str(dn),minGapTicks:[lo(dn),hi(dn)],matchedMinGap:str(co),matchedMinGapTicks:[lo(co),hi(co)],pass:cmp(dn,gate)>=0n,matchedPass:cmp(co,gate)>=0n})}
 assert(rows.length===16,'full sector complement');return {literalEdges:edges,labels:labArray(),onebodyEigenChecks:eigenChecks,onebodyOrthogonalityChecks:orthChecks,freeSpectrum:sorted,freeFermiFloors:free.map(str),priorAdjacent:ch,priorN5Upper:str(upper),priorN5Lower:n5.Ltotal,interval:mu.map(str),newSector7Floor:str(mul(Q(7,6),e6)),gate:str(gate),newMinimum:str(newMin),newMinimumTicks:[lo(newMin),hi(newMin)],matchedMinimum:str(oldMin),matchedMinimumTicks:[lo(oldMin),hi(oldMin)],passes:rows.every(r=>r.pass),matchedNonwins:rows.filter(r=>!r.matchedPass).map(r=>r.N),rows}
}

if(typeof require==='function'&&typeof module==='object'&&require.main===module){
 const fs=require('fs'),p=require('path'),crypto=require('crypto'),dir=process.argv[2],read=sha=>{const b=fs.readFileSync(p.join(dir,sha)),h=crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');assert(h===sha,'input SHA '+sha);return b.toString('utf8')};
 const p4=JSON.parse(read('e92c42e579e2cac9da6ddd13c057310a05e9de51')),p5=JSON.parse(read('d79a8f343e08966cc721a3daaad74d7d89c2e75e'));
 assert(p4.author==='d2736cd9bc23e73be939701cc34c26e6d9972386'&&p4.peer.rows==='f5c2493f93c6223b8a3d8f82b21b547956de70b3'&&p4.peer.note==='c7b72c783e446a374514ac200255b055ad253dca','adjacent independent manifest');
 assert(p5.author==='16abd0fdfc6a9a2829f5c2827de4d020b26918f5'&&p5.status==='independent PASS','neutral independent manifest');
 assert(read(p4.peer.note).includes('Independent FULL PASS'),'adjacent peer verdict');assert(read(p5.files['INDEPENDENT_AUDIT.md']).includes('— PASS'),'neutral peer verdict');
 const result=evaluate(...['04e27fa90f45681a6c855fc8d03786eca392955c','f5c2493f93c6223b8a3d8f82b21b547956de70b3','c779c30c5b12c477ee15d9386982abcc4aeebc03'].map(x=>JSON.parse(read(x))));
 console.log(JSON.stringify(result,null,2));
}
