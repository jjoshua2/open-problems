const ck=(v,m)=>{if(!v)throw Error(m)},bi=BigInt,n2=(x,y,z)=>x*x+y*y+z*z;
function geometry(src){
 ck(src.instance_id==='HEG3D/sc_114_P_57_57_1'&&src.model==='HEG3D'&&src.lattice==='sc'&&src.boundary==='P'&&src.params.N_up===57&&src.params.N_dn===57&&src.params.rs===1&&src.params.twist==='Gamma','literal source');
 let occ=[];for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++)for(let z=-2;z<=2;z++)if(n2(x,y,z)<=5)occ.push([x,y,z]);
 ck(occ.length===57&&2*occ.reduce((a,k)=>a+n2(...k),0)===396,'filled shell');
 const classes=[...new Set(occ.map(k=>k.map(Math.abs).sort((a,b)=>a-b).join()))].sort();ck(classes.length===6,'six spatial classes');
 const A=[0,1,2],perms=[];for(let i of A)for(let j of A)if(j!==i)perms.push([i,j,3-i-j]);
 const lookup=new Map(occ.map((v,i)=>[v.join(),i])),maps=[],desc=[];
 for(let p of perms)for(let s=0;s<8;s++){let sign=A.map(i=>s>>i&1?-1:1),m=occ.map(k=>lookup.get(A.map(i=>sign[i]*k[p[i]]).join()));ck(m.every(x=>x!==undefined)&&new Set(m).size===57,'shell permutation');maps.push(m);desc.push({permutation:p,sign})}
 const group=new Set(maps.map(x=>x.join()));ck(group.size===48,'48 transforms');let groupChecks=0;for(let a of maps)for(let b of maps){ck(group.has(a.map(x=>b[x]).join()),'group closure');groupChecks++}
 const n=occ.length,encode=(i,j)=>i*n+j,decode=k=>[Math.floor(k/n),k%n],direct=[],same=[];for(let i=0;i<n;i++)for(let j=0;j<n;j++){direct.push(encode(i,j));if(i<j)same.push(encode(i,j))}
 const make=(pool,type)=>{let remaining=new Set(pool),out=[];while(remaining.size){let k=remaining.values().next().value,[i,j]=decode(k),counts=new Map;const add=(a,b)=>{let t=type==='like'?encode(Math.min(a,b),Math.max(a,b)):encode(a,b);counts.set(t,(counts.get(t)||0)+1)};
 for(let m of maps){add(m[i],m[j]);if(type==='unlike')add(m[j],m[i])}
 let members=[...counts.keys()].sort((a,b)=>a-b),size=members.length,stabilizer=counts.get(k),order=type==='like'?48:96;
 ck(size*stabilizer===order&&[...counts.values()].every(n=>n===stabilizer),'orb-stabilizer');
 for(let t of members){ck(remaining.delete(t),'partition')}
 let [a,b]=decode(k);out.push({type,i:a,j:b,members,stabilizer,orbitSize:size,physicalWeight:type==='like'?2*size:size})}
 return out};
 let opp=make(direct,'unlike'),like=make(same,'like'),reps=[...opp,...like];
 ck(opp.reduce((s,r)=>s+r.orbitSize,0)===3249&&like.reduce((s,r)=>s+r.physicalWeight,0)===3192&&reps.length<=684,'full pair partition/cap');
 let all=direct.map(k=>{let [i,j]=decode(k);return {type:'unlike',i,j,physicalWeight:1}});for(let s=0;s<2;s++)for(let k of same){let [i,j]=decode(k);all.push({type:'like',i,j,physicalWeight:1})}
 ck(all.length===6441,'literal full pairs');
 return {occ,classes,groupChecks,group:desc,maps,opp,like,reps,all}
}
function qCube(R){let out=[],hist=new Map;for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let z=-R;z<=R;z++){let v=n2(x,y,z);if(v){out.push([x,y,z,v]);hist.set(v,(hist.get(v)||0)+1)}}return {out,hist}}
function census(g,pairs,R){
 let {out:q,hist:universal}=qCube(R),opposite=new Map,same=new Map,pairRows=[],base=2048,counts={opposite:{candidate:0,blocked:0,allowed:0},same:{candidate:0,blocked:0,coincident:0,zero:0,nonzero:0,swapInsideNonzero:0}};
 for(let r of pairs){let a=g.occ[r.i],b=g.occ[r.j],dx=a[0]-b[0],dy=a[1]-b[1],dz=a[2]-b[2],d2=n2(dx,dy,dz),w=r.physicalWeight,s=r.type==='like';ck(d2<=20&&Number.isSafeInteger(w)&&w>0,'hole displacement/weight');
 let blocked=0,coincident=0,zero=0,nonzero=0,inside=0;for(let [qx,qy,qz,q2]of q){let px=a[0]+qx,py=a[1]+qy,pz=a[2]+qz,rx=b[0]-qx,ry=b[1]-qy,rz=b[2]-qz;
 if(n2(px,py,pz)<=5||n2(rx,ry,rz)<=5){blocked++;continue}
 if(!s){opposite.set(q2,(opposite.get(q2)||0)+w);nonzero++;continue}
 if(px===rx&&py===ry&&pz===rz){coincident++;continue}
 let x2=n2(qx+dx,qy+dy,qz+dz);ck(x2>0&&x2<base&&q2<base,'denominator');if(q2===x2){zero++;continue}
 let k=Math.min(q2,x2)*base+Math.max(q2,x2);same.set(k,(same.get(k)||0)+w);nonzero++;if(Math.max(Math.abs(-qx-dx),Math.abs(-qy-dy),Math.abs(-qz-dz))<=R)inside++;
 }
 ck(blocked+coincident+zero+nonzero===q.length,'pair partition');let c=s?counts.same:counts.opposite;c.candidate+=w*q.length;c.blocked+=w*blocked;if(s){c.coincident+=w*coincident;c.zero+=w*zero;c.nonzero+=w*nonzero;c.swapInsideNonzero+=w*inside}else c.allowed+=w*nonzero;
 pairRows.push({type:r.type,i:r.i,j:r.j,physicalWeight:w,d2,blocked,coincident,zero,nonzero,swapInsideNonzero:s?inside:null})
 }
 ck(opposite.size+same.size<2000000,'hist cap');ck(counts.opposite.candidate===3249*q.length&&counts.same.candidate===3192*q.length,'physical weighted census');
 ck([...opposite.values()].reduce((a,b)=>a+b,0)===counts.opposite.allowed&&[...same.values()].reduce((a,b)=>a+b,0)===counts.same.nonzero,'hist total');
 return {R,nonzeroTransfers:q.length,physicalCandidates:6441*q.length,actualCandidates:pairs.length*q.length,counts,opposite:[...opposite].sort((a,b)=>a[0]-b[0]),same:[...same].sort((a,b)=>a[0]-b[0]).map(([k,c])=>[Math.floor(k/base),k%base,c]),universal:[...universal].sort((a,b)=>a[0]-b[0]),pairRows}
}
function banks(src){let g=geometry(src),R2a=census(g,g.all,2),R2b=census(g,g.reps,2);for(let k of ['counts','opposite','same','universal'])ck(JSON.stringify(R2a[k])===JSON.stringify(R2b[k]),'R2 literal vs compressed '+k);let large=census(g,g.reps,16),combined=R2a.actualCandidates+R2b.actualCandidates+large.actualCandidates;ck(combined<=26000000,'combined cap');
 return {geometry:{occ:g.occ,classes:g.classes,groupChecks:g.groupChecks,group:g.group,maps:g.maps,opp:g.opp,like:g.like},R2:{direct:Object.fromEntries(Object.entries(R2a).filter(([k])=>k!=='pairRows')),compressed:Object.fromEntries(Object.entries(R2b).filter(([k])=>k!=='pairRows')),match:true},large,combined,representatives:g.reps.length,compressionRatio:[large.physicalCandidates,large.actualCandidates],compressionPass:large.physicalCandidates>=5*large.actualCandidates}
}
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,Q=(a,b=1n)=>{a=bi(a);b=bi(b);if(b<0n){a=-a;b=-b}ck(b>0n,'den');let g=gcd(a,b);return[a/g,b/g]},add=(a,b)=>Q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),sub=(a,b)=>add(a,Q(-b[0],b[1])),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.map(String).join('/'),floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b),S=10n**36n,P=10n**18n,br=a=>{let [n,d]=a;return [String(floor(n*P,d)),String(ceil(n*P,d))]},max=(a,b)=>cmp(a,b)>=0n?a:b,min=(a,b)=>cmp(a,b)<=0n?a:b;
function norms(h,prior,meanRows){
let old=prior.rows.find(r=>r.N===114&&r.r10===10),pi=Q(bi(old.HF.pi[0]),10n**40n),L=Q(bi(old.HF.L[0]),10n**40n),fac=div(Q(1),mul(mul(pi,L),mul(pi,L))),HF=Q(bi(old.HF.total12[0]),10n**12n),U=Q(72663294022404n,10n**12n),delta=sub(HF,U),D=mul(delta,delta);
ck(cmp(HF,Q(74357865747425n,10n**12n))===0n&&cmp(delta,Q(0))>0n,'HF/U anchor');
const accumulate=(terms)=>{let lo=0n,hi=0n;for(let [n,d]of terms){lo+=floor(n*S,d);hi+=ceil(n*S,d)}return[Q(lo,S),Q(hi,S)]};
let unlike=accumulate(h.opposite.map(([a,c])=>[bi(c),bi(a)**2n])),like=accumulate(h.same.map(([a,b,c])=>[bi(c)*bi(b-a)**2n,2n*bi(a)**2n*bi(b)**2n])),univ=accumulate(h.universal.map(([a,c])=>[bi(c),bi(a)**2n]));
const R=bi(h.R),tail4=add(Q(24,R),Q(2,3n*R**3n)),C=div(add(Q(10),Q(25,R)),mul(sub(Q(1),Q(5,R)),sub(Q(1),Q(5,R)))),tail6=add(Q(8,R**3n),Q(2,5n*R**5n)),likeTailPerPair=mul(Q(1,2),mul(mul(C,C),tail6));
let tailOpp=mul(Q(3249),tail4),tailSame=mul(Q(3192),likeTailPerPair),oppBound=add(unlike[1],tailOpp),sameBound=add(like[1],tailSame),dimUpper=add(oppBound,sameBound),B=mul(fac,dimUpper),Bmatch=mul(fac,mul(Q(6441),add(univ[1],tail4))),oldB=Q(bi(old.author.B),P),oldProb=Q(bi(old.author.activeDepletion),P),oldMean=Q(28943307658062407n,P);
if(meanRows){let m=meanRows.balanced.find(z=>z.N===114&&z.r===10);ck(m.probLo===old.author.activeDepletion&&cmp(Q(bi(m.meanLo),P),oldMean)===0n,'old mean independently qualified');}const prob=b=>div(D,add(D,b)),mean=b=>min(Q(1),mul(Q(2),prob(b))),newProb=prob(B),matchedProb=prob(Bmatch),newMean=mean(B),alpha=div(D,B),gain=sub(newProb,oldProb),matchedGain=sub(newProb,matchedProb),gainMean=sub(newMean,oldMean);
const row=x=>({exact:str(x),outward18:br(x)});
return {HF_lower:row(HF),U:row(U),delta:row(delta),piLower:str(pi),Llower:str(L),unlikeFinite:unlike.map(row),likeFinite:like.map(row),universalFinite:univ.map(row),tail4PerPair:row(tail4),C:row(C),tail6PerPair:row(tail6),likeTailPerPair:row(likeTailPerPair),tailUnlike:row(tailOpp),tailLike:row(tailSame),unlikeDimensionlessUpper:row(oppBound),likeDimensionlessUpper:row(sameBound),dimensionlessUpper:row(dimUpper),physicalNormUpper:row(B),sameR16UnblockedNormUpper:row(Bmatch),priorR8NormUpper:row(oldB),oldNonHF:row(oldProb),oldMean:row(oldMean),oldConservativeSameAnchors:row(prob(oldB)),newNonHF:row(newProb),sameR16UnblockedNonHF:row(matchedProb),newConditionalP2Coeff:row(alpha),newMean:row(newMean),gain:row(gain),matchedGain:row(matchedGain),meanGain:row(gainMean),absolutePass:cmp(gain,Q(5,1000))>=0n,relativePass:cmp(gain,mul(Q(1,4),oldProb))>=0n,stretch2xPass:cmp(newProb,mul(Q(2),oldProb))>=0n,matchedStrict:cmp(newProb,matchedProb)>0n}
}


if(typeof require==='function'&&typeof module==='object'&&require.main===module){
 const fs=require('fs'),p=require('path'),crypto=require('crypto'),dir=process.argv[2],read=sha=>{let b=fs.readFileSync(p.join(dir,sha)),h=crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');ck(sha===h,'SHA '+sha);return b.toString('utf8')};
 const src=JSON.parse(read('58f9a9ebcf95cad018f08f8714c6eb452812a334')),prior=JSON.parse(read('5d227d13039c9b7e3a93d0c64b623dcf07508800')),meanRows=JSON.parse(read('a212cfc50cfa3b5b840256a095de3fcc49025594')),peer=JSON.parse(read('33b611d92e69634fae2c38b732f0d448146460d4')),meanPeer=JSON.parse(read('2eed6a99e1d4b75dff6af58ef847c8ddd6c9783f')),transfer=JSON.parse(read('8185febbf4c64b1dbc5ad81593eff6264d0c0959'));
 ck(peer.status==='independent FULL PASS'&&peer.rows==='5d227d13039c9b7e3a93d0c64b623dcf07508800','depletion prior');
 ck(meanPeer.originalPeer==='33b611d92e69634fae2c38b732f0d448146460d4'&&meanPeer.rows==='a212cfc50cfa3b5b840256a095de3fcc49025594','mean prior');
 ck(transfer.status==='Independent exact PASS'&&transfer.author==='b3d42858fd40faa953d726bf1881f7056a9488fc','SC38 prior');
 ck(read('0dd0e0baa47e4aa58f4c2040a4bd7a2852b80d76').includes('complete [.637397315921,.637397315986]'),'active U peer');
 const b=banks(src),geo=JSON.parse(read('a0bfa28982346231d09cee6826ad8ff5a397cf28')),r2=JSON.parse(read('8212a49161cda7d3beb88ac6a60efd6cb499b5fb')),direct=JSON.parse(read('f2e6fbbbc0e1050e842668e42f9661dec208e9da')),same=[];
 for(let z of [{"file":"hist/same-00.json","sha":"0df175f9409695440c692952442e52d16eb9f479","start":0,"count":4000},{"file":"hist/same-01.json","sha":"886518a5d369f6a9113df972a4d496c653545f97","start":4000,"count":4000},{"file":"hist/same-02.json","sha":"877655ea8651b1e54a3a6bbb4044490f48445b1c","start":8000,"count":4000},{"file":"hist/same-03.json","sha":"7ec5bacd0b35aaefcab8f077522e0fcb74ef845c","start":12000,"count":4000},{"file":"hist/same-04.json","sha":"e72588365881022d333b89be74a0a263f32e3a1a","start":16000,"count":4000},{"file":"hist/same-05.json","sha":"d5c5ffee351e10f5cbc670b1bf3ba73141d448a3","start":20000,"count":4000},{"file":"hist/same-06.json","sha":"2dd8a3d9a1ac3ecbee75735b6044fb671cd017b3","start":24000,"count":4000},{"file":"hist/same-07.json","sha":"ff6341ba9ecd0f839cd362bc6f6b3d0469391cc0","start":28000,"count":4000},{"file":"hist/same-08.json","sha":"67e85a8fc1e6a9be146b4416c65514c3a331ac5c","start":32000,"count":4000},{"file":"hist/same-09.json","sha":"d71c2cd21995727a12e6579a739cd1aabd544b4c","start":36000,"count":4000},{"file":"hist/same-10.json","sha":"43dd9b42ad4ccd66d069a5fa261755ebb2889981","start":40000,"count":3765}]){ck(same.length===z.start,'chunk ordering');let a=JSON.parse(read(z.sha));ck(a.length===z.count,'chunk length');same.push(...a)}
 ck(JSON.stringify(b.geometry)===JSON.stringify(geo)&&JSON.stringify(b.R2)===JSON.stringify(r2)&&JSON.stringify(b.large.same)===JSON.stringify(same)&&JSON.stringify(Object.fromEntries(Object.entries(b.large).filter(([k])=>k!=='same')))===JSON.stringify(direct),'exact complete banks');
 const r=norms(b.large,prior,meanRows);console.log(JSON.stringify({representatives:b.representatives,combined:b.combined,compressionRatio:b.compressionRatio,compressionPass:b.compressionPass,score:r},null,2));
}
