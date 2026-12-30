const ck=(v,m)=>{if(!v)throw Error(m)},bi=BigInt,n2=(x,y,z)=>x*x+y*y+z*z;
function geometry(src){
ck(src.instance_id==='HEG3D/sc_38_P_19_19_1'&&src.model==='HEG3D'&&src.params.N_up===19&&src.params.N_dn===19&&src.params.rs===1&&src.params.twist==='Gamma'&&src.boundary==='P','literal source');
let occ=[];for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++)for(let z=-1;z<=1;z++)if(n2(x,y,z)<=2)occ.push([x,y,z]);
ck(occ.length===19&&occ.reduce((a,k)=>a+n2(...k),0)*2===60,'filled shell');
const R=16,q=[];let universal=new Map;for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let z=-R;z<=R;z++){let a=n2(x,y,z);if(!a)continue;q.push([x,y,z,a]);universal.set(a,(universal.get(a)||0)+1)}
ck(q.length===35936,'cube');let pairs=[];for(let a=0;a<19;a++)for(let b=0;b<19;b++)pairs.push([0,a,b]);for(let s=1;s<=2;s++)for(let a=0;a<19;a++)for(let b=a+1;b<19;b++)pairs.push([s,a,b]);
ck(pairs.length===703&&pairs.length*q.length===25263008&&pairs.length*q.length<=26000000,'fixed candidate cap');
return {occ,R,q,universal,pairs}
}
function census(g){
let opposite=new Map,same=new Map,pairRows=[],counts={opposite:{candidate:0,blocked:0,allowed:0},same:{candidate:0,blocked:0,coincident:0,zero:0,nonzero:0}},base=1024;
for(let [s,i,j]of g.pairs){let a=g.occ[i],b=g.occ[j],dx=a[0]-b[0],dy=a[1]-b[1],dz=a[2]-b[2],d2=n2(dx,dy,dz);ck(d2<=8,'hole displacement');
let blocked=0,coincident=0,zero=0,nonzero=0,inside=0;for(let [qx,qy,qz,q2]of g.q){
let px=a[0]+qx,py=a[1]+qy,pz=a[2]+qz,rx=b[0]-qx,ry=b[1]-qy,rz=b[2]-qz;
if(n2(px,py,pz)<=2||n2(rx,ry,rz)<=2){blocked++;continue}
if(s===0){opposite.set(q2,(opposite.get(q2)||0)+1);nonzero++;continue}
if(px===rx&&py===ry&&pz===rz){coincident++;continue}
let x2=n2(qx+dx,qy+dy,qz+dz);ck(x2>0&&x2<base&&q2<base,'exchange denominator');if(q2===x2){zero++;continue}
let a2=Math.min(q2,x2),b2=Math.max(q2,x2),key=a2*base+b2;same.set(key,(same.get(key)||0)+1);nonzero++;
// Exchange orientation can leave finite cube; retain global factor 1/2 regardless.
let sx=-qx-dx,sy=-qy-dy,sz=-qz-dz; if(Math.max(Math.abs(sx),Math.abs(sy),Math.abs(sz))<=g.R)inside++;
}
ck(blocked+coincident+zero+nonzero===g.q.length,'per pair partition');
let c=s===0?counts.opposite:counts.same;c.candidate+=g.q.length;c.blocked+=blocked;if(s===0)c.allowed+=nonzero;else{c.coincident+=coincident;c.zero+=zero;c.nonzero+=nonzero}
pairRows.push({species:s,i,j,d2,blocked,coincident,zero,nonzero,swapInsideNonzero:s===0?null:inside})
}
ck(opposite.size+same.size<=2000000,'hist cap');ck(counts.opposite.candidate===361*35936&&counts.same.candidate===342*35936,'pair counts');
ck([...opposite.values()].reduce((a,b)=>a+b,0)===counts.opposite.allowed&&[...same.values()].reduce((a,b)=>a+b,0)===counts.same.nonzero,'hist counts');
return {R:g.R,occupied:g.occ,candidates:g.q.length*g.pairs.length,pairRows,counts,opposite:[...opposite].sort((a,b)=>a[0]-b[0]),same:[...same].sort((a,b)=>a[0]-b[0]).map(([k,c])=>[Math.floor(k/base),k%base,c]),universal:[...g.universal].sort((a,b)=>a[0]-b[0])}
}
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,Q=(a,b=1n)=>{a=bi(a);b=bi(b);if(b<0n){a=-a;b=-b}ck(b>0n,'den');let g=gcd(a,b);return[a/g,b/g]},add=(a,b)=>Q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),sub=(a,b)=>add(a,Q(-b[0],b[1])),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.map(String).join('/'),floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b),S=10n**36n,P=10n**18n,br=a=>{let [n,d]=a;return [String(floor(n*P,d)),String(ceil(n*P,d))]},max=(a,b)=>cmp(a,b)>=0n?a:b,min=(a,b)=>cmp(a,b)<=0n?a:b;
function norms(h,prior,meanRows){
let old=prior.rows.find(r=>r.N===38&&r.r10===10),pi=Q(bi(old.HF.pi[0]),10n**40n),L=Q(bi(old.HF.L[0]),10n**40n),fac=div(Q(1),mul(mul(pi,L),mul(pi,L))),HF=Q(bi(old.HF.total12[0]),10n**12n),U=Q(20501338150486n,10n**12n),delta=sub(HF,U),D=mul(delta,delta);
ck(str(HF)==='10765815065681/500000000000'&&cmp(delta,Q(0))>0n,'HF/U anchor');
const accumulate=(terms)=>{let lo=0n,hi=0n;for(let [n,d]of terms){lo+=floor(n*S,d);hi+=ceil(n*S,d)}return[Q(lo,S),Q(hi,S)]};
let unlike=accumulate(h.opposite.map(([a,c])=>[bi(c),bi(a)**2n])),like=accumulate(h.same.map(([a,b,c])=>[bi(c)*bi(b-a)**2n,2n*bi(a)**2n*bi(b)**2n])),univ=accumulate(h.universal.map(([a,c])=>[bi(c),bi(a)**2n]));
const R=bi(h.R),tail4=add(Q(24,R),Q(2,3n*R**3n)),C=div(add(Q(6),Q(9,R)),mul(sub(Q(1),Q(3,R)),sub(Q(1),Q(3,R)))),tail6=add(Q(8,R**3n),Q(2,5n*R**5n)),likeTailPerPair=mul(Q(1,2),mul(mul(C,C),tail6));
let tailOpp=mul(Q(361),tail4),tailSame=mul(Q(342),likeTailPerPair),oppBound=add(unlike[1],tailOpp),sameBound=add(like[1],tailSame),dimUpper=add(oppBound,sameBound),B=mul(fac,dimUpper),Bmatch=mul(fac,mul(Q(703),add(univ[1],tail4))),oldB=Q(bi(old.author.B),P),oldProb=Q(bi(old.author.activeDepletion),P),oldMean=mul(Q(2),oldProb);
if(meanRows){let m=meanRows.balanced.find(z=>z.N===38&&z.r===10);ck(m.probLo===old.author.activeDepletion&&cmp(Q(bi(m.meanLo),P),oldMean)===0n,'old mean independently qualified');}const prob=b=>div(D,add(D,b)),mean=b=>min(Q(1),mul(Q(2),prob(b))),newProb=prob(B),matchedProb=prob(Bmatch),newMean=mean(B),alpha=div(D,B),gain=sub(newProb,oldProb),matchedGain=sub(newProb,matchedProb),gainMean=sub(newMean,oldMean);
const row=x=>({exact:str(x),outward18:br(x)});
return {HF_lower:row(HF),U:row(U),delta:row(delta),piLower:str(pi),Llower:str(L),unlikeFinite:unlike.map(row),likeFinite:like.map(row),universalFinite:univ.map(row),tail4PerPair:row(tail4),C:row(C),tail6PerPair:row(tail6),likeTailPerPair:row(likeTailPerPair),tailUnlike:row(tailOpp),tailLike:row(tailSame),unlikeDimensionlessUpper:row(oppBound),likeDimensionlessUpper:row(sameBound),dimensionlessUpper:row(dimUpper),physicalNormUpper:row(B),sameR16UnblockedNormUpper:row(Bmatch),priorR8NormUpper:row(oldB),oldNonHF:row(oldProb),oldMean:row(oldMean),oldConservativeSameAnchors:row(prob(oldB)),newNonHF:row(newProb),sameR16UnblockedNonHF:row(matchedProb),newConditionalP2Coeff:row(alpha),newMean:row(newMean),gain:row(gain),matchedGain:row(matchedGain),meanGain:row(gainMean),absolutePass:cmp(gain,Q(5,1000))>=0n,relativePass:cmp(gain,mul(Q(1,4),oldProb))>=0n,stretch2xPass:cmp(newProb,mul(Q(2),oldProb))>=0n,matchedStrict:cmp(newProb,matchedProb)>0n}
}

if(typeof require==='function'&&typeof module==='object'&&require.main===module){
 const fs=require('fs'),p=require('path'),crypto=require('crypto'),dir=process.argv[2],read=sha=>{let b=fs.readFileSync(p.join(dir,sha)),h=crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');ck(h===sha,'blob SHA '+sha);return b.toString('utf8')};
 const src=JSON.parse(read('a6e9cecaba72dc5afa084c44b4df46f2a1e1a11e')),prior=JSON.parse(read('5d227d13039c9b7e3a93d0c64b623dcf07508800')),meanRows=JSON.parse(read('a212cfc50cfa3b5b840256a095de3fcc49025594')),peer=JSON.parse(read('33b611d92e69634fae2c38b732f0d448146460d4')),meanPeer=JSON.parse(read('2eed6a99e1d4b75dff6af58ef847c8ddd6c9783f'));
 ck(peer.status==='independent FULL PASS'&&peer.rows==='5d227d13039c9b7e3a93d0c64b623dcf07508800','original peer verified');
 ck(meanPeer.originalPeer==='33b611d92e69634fae2c38b732f0d448146460d4'&&meanPeer.rows==='a212cfc50cfa3b5b840256a095de3fcc49025594','mean peer');
 ck(read('39c383ffffa2ed53797ddb8e3c2f35c602073b1e').includes('— PASS')&&read('1b616bdae30e482acfb6af9761ad7441d0619c7d').includes('539508898697/1000000000000')&&read('59bb822890df5c1c584c8299c40fee178c471d62').includes('CAR and directed energy PASS 3 1'),'source energy exact peer');
 const h=census(geometry(src)),small=JSON.parse(read('8b7f391973e3408800371ee706ba88e330fb9b7a')),pairs=JSON.parse(read('34a0e507a8c153f071b31384aab604e2a4d062ef')),same=[];
 for(let z of [{"file":"hist/same-00.json","start":0,"count":4000,"sha":"2208e127e21e5a9d54e4405aa5835c6c7cdb04f4"},{"file":"hist/same-01.json","start":4000,"count":4000,"sha":"d6ee0fc1c35f1f09fdae398a729f5d23d48a4ba1"},{"file":"hist/same-02.json","start":8000,"count":4000,"sha":"bd4917af03b36ac8f9c82bec568e8256c7df2a96"},{"file":"hist/same-03.json","start":12000,"count":4000,"sha":"4e510d2a05e53f9f518f8abc2b9e59261f8fccca"},{"file":"hist/same-04.json","start":16000,"count":3818,"sha":"4ffaab57cb4cb2ebd23bdeacb4d1cc05a866fdb2"}]){ck(same.length===z.start,'hist order');let a=JSON.parse(read(z.sha));ck(a.length===z.count,'hist length');same.push(...a)}
 ck(JSON.stringify(h.same)===JSON.stringify(same)&&JSON.stringify(h.pairRows)===JSON.stringify(pairs)&&JSON.stringify(Object.fromEntries(Object.entries(h).filter(([k])=>k!=='same'&&k!=='pairRows')))===JSON.stringify(small),'exact bank replay');
 console.log(JSON.stringify(norms(h,prior,meanRows),null,2));
}
