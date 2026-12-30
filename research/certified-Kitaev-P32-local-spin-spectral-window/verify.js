const ck=(x,m)=>{if(!x)throw Error(m)},pc=x=>{let n=0;while(x){x&=x-1;n++}return n},bi=BigInt,D=10n**10n;
function geometry(src,prior){
ck(src.instance_id==='Kitaev/honeycomb-4x4_32_P_K-1'&&src.model==='Kitaev'&&src.n_sites===32&&src.boundary==='P'&&src.params.K===-1&&src.params.J===0&&src.params.Gamma===0,'literal source');
 const n=16,i=(x,y)=>((x+4)%4)*4+(y+4)%4,es=[];for(let x=0;x<4;x++)for(let y=0;y<4;y++){let a=i(x,y);for(let [b,c]of [[i(x-1,y),0],[i(x,y-1),1],[a,2]])es.push({id:es.length,a,b,c,x,y})}
 ck(es.length===48&&new Set(es.map(e=>[e.a,e.b].join())).size===48,'physical graph');
 const parent=Array.from({length:32},(_,i)=>i),root=i=>{while(parent[i]!==i)i=parent[i];return i},tree=[],chords=[];for(let e of es){let a=root(e.a),b=root(16+e.b);if(a!==b){parent[a]=b;tree.push(e.id)}else chords.push(e.id)}ck(tree.length===31&&chords.length===17,'exact prior tree');
 const byPair=new Map(es.map(e=>[e.a+','+e.b,e.id])),faces=[];for(let x=0;x<4;x++)for(let y=0;y<4;y++){let a=[i(x,y),i(x-1,y+1),i(x,y+1)],b=[i(x-1,y),i(x-1,y+1),i(x,y)];faces.push(a.flatMap((v,k)=>[byPair.get(v+','+b[k]),byPair.get(a[(k+1)%3]+','+b[k])]))}
 ck(faces.every(l=>l.length===6&&l.every(k=>k!==undefined)&&new Set(l).size===6)&&new Set(faces.map(l=>l.slice().sort((a,b)=>a-b).join())).size===16,'distinct elementary faces');
 const incidence=es.map(e=>faces.reduce((m,l,i)=>m^((l.includes(e.id)?1:0)<<i),0));ck(incidence.every(m=>pc(m)===2),'two distinct adjacent faces');
 let adj=Array.from({length:32},()=>[]),q=[0],seen=new Set(q);for(let id of tree){let e=es[id];adj[e.a].push([16+e.b,id]);adj[16+e.b].push([e.a,id])}for(let a of q)for(let [b]of adj[a])if(!seen.has(b)){q.push(b);seen.add(b)}ck(seen.size===32,'connected spanning tree');
 const bit=id=>{let j=chords.indexOf(id);return j<0?0:1<<j},flux=mask=>faces.reduce((m,l,k)=>m^((pc(mask&l.reduce((v,id)=>v^bit(id),0))%2)<<k),0);
 function reduceSigns(signs){let rho=Array(32).fill(0);rho[0]=1;for(let a of q)for(let [b,id]of adj[a])if(!rho[b])rho[b]=rho[a]*signs[id];ck(rho.every(x=>x===1||x===-1),'gauge');let out=es.map(e=>rho[e.a]*signs[e.id]*rho[16+e.b]);ck(tree.every(id=>out[id]===1),'tree restored');return {mask:chords.reduce((m,id,j)=>m^((out[id]===-1?1:0)<<j),0),rho}}
 let fms=faces.map(l=>l.reduce((v,id)=>v^bit(id),0)),piv=Array(17).fill(0),faceRank=0;for(let v of fms){while(v){let j=31-Math.clz32(v);if(piv[j])v^=piv[j];else{piv[j]=v;faceRank++;break}}}ck(faceRank===15,'face rank');let ground=prior.groundClasses;ck(ground.join()==='31881,98953,130560'&&prior.sign===1&&prior.groundMultiplicity===3,'prior anchors');
 for(let row of prior.rows){let r=reduceSigns(es.map(e=>e.c===0&&e.x===0?row.sx:e.c===1&&e.y===0?row.sy:1));ck(r.mask===row.mask&&flux(r.mask)===0,'same prior ordered gauge label')}
 let order=es.flatMap(e=>[4*e.a+e.c,4*(16+e.b)+e.c]);for(let a=0;a<n;a++)order.push(4*a+3,4*(16+a)+3);let inv=order.reduce((s,v,k)=>s+order.slice(k+1).filter(x=>x<v).length,0);ck(new Set(order).size===128&&inv===prior.inv&&(-1)**inv===prior.sign,'global D parity');
 const site=Array.from({length:32},()=>Array(3));for(let e of es){site[e.a][e.c]=e.id;site[16+e.b][e.c]=e.id}ck(site.every(a=>a.length===3&&new Set(a).size===3&&a.every(x=>x!==undefined)),'one bond per color');
 const overlap=(a,b)=>a.filter(x=>b.includes(x)).length;let linkChecks=0,physicalChecks=0,faceChecks=0;
 for(let a=0;a<32;a++)for(let c=0;c<3;c++){let s=[4*a+c,4*a+3];for(let e of es){let u=[4*e.a+e.c,4*(16+e.b)+e.c];ck((overlap(s,u)%2===1)===(e.id===site[a][c]),'one link flip');linkChecks++}for(let j=0;j<32;j++){ck(overlap(s,[4*j,4*j+1,4*j+2,4*j+3])%2===0,'physical spin');physicalChecks++}}
 // Each Pauli spin conjugates its own-color incident bond with + and perpendicular colors with -.
 let momentCounts=Array(48).fill(0),bondConjugationChecks=0;for(let a=0;a<32;a++)for(let c=0;c<3;c++)for(let e of es){let incident=e.a===a||16+e.b===a,physicalBond=[4*e.a+e.c,4*e.a+3,4*(16+e.b)+e.c,4*(16+e.b)+3],spin=[4*a+c,4*a+3];ck((overlap(spin,physicalBond)%2===1)===(incident&&e.c!==c),'Pauli bond conjugation sign');bondConjugationChecks++;if(incident&&e.c!==c)momentCounts[e.id]++}
 ck(momentCounts.every(x=>x===4),'aggregate double bond occurrence');
 let maps=[];for(let mask of ground)for(let e of es){let signs=es.map(f=>((mask&bit(f.id))?-1:1)*(f.id===e.id?-1:1)),r=reduceSigns(signs);ck(flux(r.mask)===incidence[e.id]&&pc(flux(r.mask))===2&&!ground.includes(r.mask),'reachable two flux');maps.push({ground:mask,edge:e.id,targetMask:r.mask,flux:flux(r.mask),gaugeVertexBits:String(r.rho.reduce((v,s,i)=>v|(s===-1?1n<<bi(i):0n),0n))})}
 ck(maps.length===144,'fixed map cap');for(let e of es)ck(new Set(maps.filter(r=>r.edge===e.id).map(r=>r.targetMask)).size===3,'fixed edge bijection');
 return {es,tree,chords,faces,incidence,faceRank,inv,site,linkChecks,physicalChecks,bondConjugationChecks,momentCounts,maps}
}
const det=M=>{let a=M.map(r=>r.slice()),p=1n,sg=1n;for(let k=0;k<a.length-1;k++){if(a[k][k]===0n){let j=k+1;while(j<a.length&&a[j][k]===0n)j++;if(j===a.length)return 0n;[a[k],a[j]]=[a[j],a[k]];sg=-sg}let d=a[k][k];for(let i=k+1;i<a.length;i++)for(let j=k+1;j<a.length;j++){let v=d*a[i][j]-a[i][k]*a[k][j];ck(v%p===0n,'det exact division');a[i][j]=v/p}for(let i=k+1;i<a.length;i++)a[i][k]=0n;p=d}return sg*a.at(-1).at(-1)};
const mm=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,x,i)=>s+x*B[i][j],0n)));
function char(C){const n=C.length;let pow=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?1n:0n)),tr=[0n],pol=[1n];for(let k=1;k<=n;k++){pow=mm(pow,C);tr[k]=pow.reduce((s,r,i)=>s+r[i],0n);let v=0n;for(let j=1;j<=k;j++)v-=pol[k-j]*tr[j];ck(v%bi(k)===0n,'Newton exact');pol.push(v/bi(k))}return pol}
const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a},trim=p=>{while(p.length&&p.at(-1)===0n)p.pop();return p},norm=p=>{trim(p);let g=p.reduce(gcd,0n);return g>1n?p.map(x=>x/g):p},der=p=>p.slice(1).map((x,i)=>x*bi(i+1));
function rem(a,b){a=a.slice();while(a.length>=b.length){let k=a.length-b.length,w=b.at(-1),v=a.at(-1);a=a.map(x=>x*abs(w));for(let i=0;i<b.length;i++)a[k+i]-=v*(w<0n?-1n:1n)*b[i];a=norm(a)}return a}
function sturm(p){let seq=[p,norm(der(p))];while(seq.at(-1).length){let z=rem(seq.at(-2),seq.at(-1)).map(x=>-x);if(!z.length)break;seq.push(z)}return seq.filter(p=>p.length)}
function value(p,m){let z=p.at(-1),pow=1n;for(let j=p.length-2;j>=0;j--){pow*=D;z=z*m+p[j]*pow}return z}
function sign(p,m,side){let t=p,k=0;while(t.length){let v=value(t,m);if(v)return(v<0n?-1:1)*(side<0&&k%2?-1:1);t=der(t);k++}throw Error('zero polynomial')}
function variation(seq,m,side){let last=0,v=0;for(let p of seq){let t=sign(p,m,side);if(last&&last!==t)v++;last=t}return v}
function sqrt(n){let a=0n,b=1n;while(b*b<=n)b*=2n;while(b-a>1n){let m=(a+b)/2n;if(m*m<=n)a=m;else b=m}return[a,b]}
function isolate(poly,cap){
 let p=poly.slice().reverse(),seqs=[];while(p.length>1){let seq=sturm(p);seqs.push(seq);p=seq.at(-1);if(p.length===1)break}
 let evals=0,cache=new Map;const v=x=>{let k=x.toString();if(cache.has(k))return cache.get(k);let t=0;for(let s of seqs){ck(cap.used<100000,'Sturm cap');cap.used++;evals++;t+=variation(s,x,1)}cache.set(k,t);return t};
 const zero=poly.slice().reverse().findIndex(x=>x!==0n);ck(zero>=0,'zero multiplicity');
 // count roots in (left,right] including multiplicity via sum over successive gcd towers.
 const lo=0n,hi=9n*D,vl=v(lo),vh=v(hi);ck(vl-vh===16-zero,'positive root count');
 // no negative root assumed from C=B B^T PSD, all roots <=9 by row/column sums of |B|=3.
 let clusters=zero?[{l:0n,u:0n,m:zero}]:[],stack=[[lo,hi,vl,vh]];
 while(stack.length){let [a,b,va,vb]=stack.pop(),count=va-vb;if(!count)continue;ck(count>0,'monotone Sturm');if(b-a<=1n){clusters.push({l:a,u:b,m:count});continue}let m=(a+b)/2n,vm=v(m);ck(va>=vm&&vm>=vb,'monotone CDF');stack.push([m,b,vm,vb],[a,m,va,vm])}
 clusters.sort((a,b)=>a.l<b.l?-1:a.l>b.l?1:0);ck(clusters.reduce((s,x)=>s+x.m,0)===16,'all roots');
 let last=0n;for(let c of clusters){ck(c.l>=last&&c.u>=c.l,'root clusters');last=c.u;let [slo]=sqrt(c.l*D),[a,b]=sqrt(c.u*D);let shi=a*a===c.u*D?a:b;c.slo=slo;c.shi=shi;ck(slo*slo<=c.l*D&&shi*shi>=c.u*D,'outward sqrt')}
 return {clusters:clusters.map(c=>({lo:String(c.l),hi:String(c.u),multiplicity:c.m,slo:String(c.slo),shi:String(c.shi)})),zero,sturmEvaluations:evals,gcdTowers:seqs.map(x=>x[0].length-1)}
}
function spectra(g){let {es,chords,maps}=g,cap={used:0},sectors=[],polys=new Map,unique=new Set(maps.map(r=>r.targetMask));ck(unique.size<=144,'B cap');
 for(let mask of unique){let B=Array.from({length:16},()=>Array(16).fill(0n));for(let e of es){let j=chords.indexOf(e.id);B[e.a][e.b]=j>=0&&(mask>>j&1)?-1n:1n}
 ck(B.every(r=>r.reduce((s,v)=>s+abs(v),0n)===3n)&&B.every((_,j)=>B.reduce((s,r)=>s+abs(r[j]),0n)===3n),'operator norm≤3');
 let C=mm(B,B[0].map((_,j)=>B.map(r=>r[j]))),d=det(B),pol=char(C);ck(pol[0]===1n&&pol[1]===-48n&&pol.at(-1)===d*d,'char trace determinant');
 let key=pol.map(String).join(),iso=polys.get(key);if(!iso){iso=isolate(pol,cap);polys.set(key,iso)}ck((d===0n)===(iso.zero>0),'zero determinant');
 let target=(-1)**pc(mask),vac=d>0n?1:d<0n?-1:0,odd=vac!==0&&vac!==target,rs=iso.clusters;let low=-rs.reduce((s,r)=>s+bi(r.multiplicity)*bi(r.shi),0n)+(odd?2n*bi(rs[0].slo):0n),high=-rs.reduce((s,r)=>s+bi(r.multiplicity)*bi(r.slo),0n)+(odd?2n*bi(rs[0].shi):0n);
 sectors.push({mask,det:String(d),char:pol.map(String),target,vac,odd,nullity:iso.zero,physicalRaw:[String(low),String(high)]})
 }
 let groups=[...polys].map(([key,iso])=>({char:key.split(','),...iso}));
 return {sectors,groups,Bcount:unique.size,SturmCalls:cap.used}
}
function summary(src,prior){let g=geometry(src,prior),s=spectra(g),m=new Map(s.sectors.map(x=>[x.mask,x])),E0U=-251281742990n,E0L=-251281743010n; // registered raw bracket 1e-10
 const mn=a=>a.reduce((x,y)=>x<y?x:y),mx=a=>a.reduce((x,y)=>x>y?x:y),fmt=n=>{let v=25n*n,sg=v<0n?'-':'',a=(v<0n?-v:v).toString().padStart(13,'0');return sg+a.slice(0,-12)+'.'+a.slice(-12)};
 for(let r of g.maps){let z=m.get(r.targetMask);r.physicalRaw=z.physicalRaw;r.gapLowerRaw=String(bi(z.physicalRaw[0])-E0U)}
 let edgeGaps=g.es.map(e=>({edge:e.id,color:e.c,sites:[e.a,16+e.b],lowerRaw:String(mn(g.maps.filter(x=>x.edge===e.id).map(x=>bi(x.gapLowerRaw)))),physicalLower:fmt(mn(g.maps.filter(x=>x.edge===e.id).map(x=>bi(x.gapLowerRaw))))}));
 let lower=mn(edgeGaps.map(x=>bi(x.lowerRaw))),best=mx(edgeGaps.map(x=>bi(x.lowerRaw))),aggNum=-E0L,aggDen=48n*D,aggUp=(aggNum*10n**12n+aggDen-1n)/aggDen,old=68631000n; // raw .0068631 *1e10
 ck(aggUp>0n,'aggregate positive');
 return {geometry:g,spectra:s,edgeGaps,rawGroundRegistered:[String(E0L),String(E0U)],allLocalPhysicalLower:fmt(lower),bestPairPhysicalLower:fmt(best),matchedGenericPhysicalLower:'0.001715775',aggregateMass:'24',aggregateFirstMoment:'-2 E0 (physical)',aggregateUpperFraction:[String(aggNum),String(aggDen)],aggregateUpper12:String(aggUp),primaryPass:lower>=2000000000n&&lower>=10n*old,aggregatePass:aggUp<=530000000000n,ordered:25n*lower<=aggUp}
}

if(typeof require==='function'&&typeof module==='object'&&require.main===module){
 const fs=require('fs'),p=require('path'),crypto=require('crypto'),dir=process.argv[2],read=sha=>{let b=fs.readFileSync(p.join(dir,sha)),h=crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');ck(sha===h,'blob SHA '+sha);return b.toString('utf8')};
 const peer=JSON.parse(read('03032e693df3c30b92461153c6164cb72f3fe138')),proof=JSON.parse(read('7abbc49237d3b8d93acb64a9d9ace020fd6c07aa')),prior=JSON.parse(read('98d02edf64de1c886ce362744cf25ba1a7d98b55')),src=JSON.parse(read('3e1383217f62c78691212c2e4d79d5219d3bcb2f'));
 ck(peer.status==='independent FULL PASS'&&peer.author==='426dfe5b4933f94d80a6e67e3b3b63e2b6b29592'&&peer.files['rows.json']==='7abbc49237d3b8d93acb64a9d9ace020fd6c07aa','prior ground peer');
 ck(proof.masks.join()===prior.groundClasses.join()&&proof.multiplicity===3&&proof.physicalHilbert==='4294967296'&&proof.faceRank===15&&proof.globalSign===1,'prior full physical scope');
 const z=bi(proof.scale);ck(bi(proof.ground[0])*D>=-251281743010n*z&&bi(proof.ground[1])*D<=-251281742990n*z,'fixed ground bracket');ck(bi(proof.vort)*D>=68631000n*z,'prior graph vortex bound');
 console.log(JSON.stringify(summary(src,prior),null,2));
}
