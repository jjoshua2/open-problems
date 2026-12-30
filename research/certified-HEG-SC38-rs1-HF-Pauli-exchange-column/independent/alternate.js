function census(src,small,pairExpected,sameExpected){
const ck=(x,m)=>{if(!x)throw Error(m)},eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b),R=16,norm=(x,y,z)=>x*x+y*y+z*z;
ck(src.instance_id==="HEG3D/sc_38_P_19_19_1"&&src.model==="HEG3D"&&src.params.N_up===19&&src.params.N_dn===19&&src.params.rs===1&&src.params.twist==="Gamma"&&src.boundary==="P","source");
let occ=[];for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++)for(let z=-2;z<=2;z++)if(norm(x,y,z)<=2)occ.push([x,y,z]);ck(occ.length===19&&2*occ.reduce((s,k)=>s+norm(...k),0)===60,"closed shell");
let pairs=[];for(let i=0;i<19;i++)for(let j=0;j<19;j++)pairs.push([0,i,j]);for(let s=1;s<=2;s++)for(let i=0;i<19;i++)for(let j=i+1;j<19;j++)pairs.push([s,i,j]);
let uni=new Uint32Array(1024),opp=new Uint32Array(1024),same=new Uint32Array(1024*1024),nq=0;for(let z=-R;z<=R;z++)for(let y=-R;y<=R;y++)for(let x=-R;x<=R;x++){let d=norm(x,y,z);if(d){uni[d]++;nq++}}
let counts={opposite:{candidate:0,blocked:0,allowed:0},same:{candidate:0,blocked:0,coincident:0,zero:0,nonzero:0}},pairRows=[];
for(let [species,i,j] of pairs){let [ax,ay,az]=occ[i],[bx,by,bz]=occ[j],cx=ax+bx,cy=ay+by,cz=az+bz,d2=norm(ax-bx,ay-by,az-bz),blocked=0,coincident=0,zero=0,nonzero=0,sw=0;
for(let pz=az-R;pz<=az+R;pz++)for(let py=ay-R;py<=ay+R;py++)for(let px=ax-R;px<=ax+R;px++){let d=norm(px-ax,py-ay,pz-az);if(!d)continue;let rx=cx-px,ry=cy-py,rz=cz-pz;if(norm(px,py,pz)<=2||norm(rx,ry,rz)<=2){blocked++;continue}
if(!species){opp[d]++;nonzero++;continue}if(px===rx&&py===ry&&pz===rz){coincident++;continue}let e=norm(px-bx,py-by,pz-bz);ck(e>0&&e<1024&&d<1024,"den");if(d===e){zero++;continue}let l=d<e?d:e,h=d<e?e:d;same[l*1024+h]++;nonzero++;if(Math.abs(rx-ax)<=R&&Math.abs(ry-ay)<=R&&Math.abs(rz-az)<=R)sw++}
ck(blocked+coincident+zero+nonzero===nq,"all");
if(species){counts.same.candidate+=nq;counts.same.blocked+=blocked;counts.same.coincident+=coincident;counts.same.zero+=zero;counts.same.nonzero+=nonzero}else{counts.opposite.candidate+=nq;counts.opposite.blocked+=blocked;counts.opposite.allowed+=nonzero}
pairRows.push({species,i,j,d2,blocked,coincident,zero,nonzero,swapInsideNonzero:species?sw:null})
}
let hist=a=>Array.from(a, (c,i)=>[i,c]).filter(x=>x[1]),sameH=[];for(let i=0;i<same.length;i++)if(same[i])sameH.push([i>>10,i&1023,same[i]]);
let out={R,occupied:occ,candidates:nq*pairs.length,pairRows,counts,opposite:hist(opp),same:sameH,universal:hist(uni)};
ck(eq(Object.fromEntries(Object.entries(out).filter(([k])=>k!=="same"&&k!=="pairRows")),small)&&eq(pairRows,pairExpected)&&eq(sameH,sameExpected),"entire bank");return out}

function scores(h,prior,meanRows,expected){
const ck=(x,m)=>{if(!x)throw Error(m)},gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a},Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);ck(b>0n,"den");let d=gcd(a,b);return[a/d,b/d]},add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.map(String).join("/"),fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),S=10n**36n,P=10n**18n,row=a=>({exact:str(a),outward18:[String(fl(P*a[0],a[1])),String(ce(P*a[0],a[1]))]});
let old=prior.rows.find(x=>x.N===38&&x.r10===10),pi=Q(old.HF.pi[0],10n**40n),L=Q(old.HF.L[0],10n**40n),HF=Q(old.HF.total12[0],10n**12n),U=Q(20501338150486n,10n**12n),delta=sub(HF,U),D=mul(delta,delta);
ck(cmp(delta,Q(0))>0n,"gap");
function sum(hist,exchange){let a=0n,b=0n;for(let r of hist){let l=BigInt(r[0]),n,d;if(exchange){let k=BigInt(r[1]);n=BigInt(r[2])*(k-l)**2n;d=2n*l*l*k*k}else{n=BigInt(r[1]);d=l*l}let v=n*S/d;a+=v;b+=v+(n*S%d!==0n?1n:0n)}return[Q(a,S),Q(b,S)]}
let unlike=sum(h.opposite,false),like=sum(h.same,true),univ=sum(h.universal,false),R=BigInt(h.R),t4=Q(72n*R*R+2n,3n*R**3n),C=Q(R*(6n*R+9n),(R-3n)**2n),t6=Q(40n*R*R+2n,5n*R**5n),tLike=mul(Q(1,2),mul(mul(C,C),t6)),tailOpp=mul(Q(361),t4),tailSame=mul(Q(342),tLike),op=add(unlike[1],tailOpp),sa=add(like[1],tailSame),dimension=add(op,sa),fac=Q(pi[1]**2n*L[1]**2n,pi[0]**2n*L[0]**2n),B=mul(fac,dimension),match=mul(fac,mul(Q(703),add(univ[1],t4))),oldB=Q(old.author.B,P),oldProb=Q(old.author.activeDepletion,P),oldMean=mul(Q(2),oldProb),m=meanRows.balanced.find(z=>z.N===38&&z.r===10);
ck(m.probLo===old.author.activeDepletion&&cmp(Q(m.meanLo,P),oldMean)===0n,"prior mean");
let prob=b=>div(D,add(D,b)),p=prob(B),pm=prob(match),alpha=div(D,B),mean=cmp(alpha,Q(1))<=0n?div(mul(Q(2),alpha),add(Q(1),alpha)):Q(1),gain=sub(p,oldProb),matchedGain=sub(p,pm),meanGain=sub(mean,oldMean);
let out={HF_lower:row(HF),U:row(U),delta:row(delta),piLower:str(pi),Llower:str(L),unlikeFinite:unlike.map(row),likeFinite:like.map(row),universalFinite:univ.map(row),tail4PerPair:row(t4),C:row(C),tail6PerPair:row(t6),likeTailPerPair:row(tLike),tailUnlike:row(tailOpp),tailLike:row(tailSame),unlikeDimensionlessUpper:row(op),likeDimensionlessUpper:row(sa),dimensionlessUpper:row(dimension),physicalNormUpper:row(B),sameR16UnblockedNormUpper:row(match),priorR8NormUpper:row(oldB),oldNonHF:row(oldProb),oldMean:row(oldMean),oldConservativeSameAnchors:row(prob(oldB)),newNonHF:row(p),sameR16UnblockedNonHF:row(pm),newConditionalP2Coeff:row(alpha),newMean:row(mean),gain:row(gain),matchedGain:row(matchedGain),meanGain:row(meanGain),absolutePass:cmp(gain,Q(5,1000))>=0n,relativePass:cmp(gain,mul(Q(1,4),oldProb))>=0n,stretch2xPass:cmp(p,mul(Q(2),oldProb))>=0n,matchedStrict:cmp(p,pm)>0n};ck(JSON.stringify(out)===JSON.stringify(expected),"directed exact scalars");return out
}
if(typeof module!=='undefined')module.exports={census,scores};
