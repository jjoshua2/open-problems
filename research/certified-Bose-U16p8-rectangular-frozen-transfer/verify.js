// Standalone Node: node verify.js <frozen-input-dir>
// Physical H5 = 84 D - 5 K; normalized fixed-N tile product.
const assert=(v,m)=>{if(!v)throw Error(m)},bi=BigInt, S=10n**12n, fac=[1n,1n,2n,6n,24n];
const zero=n=>Array(n).fill(0n),str=a=>a.map(String),sum=a=>a.reduce((x,y)=>x+y,0n);
const ceil=(a,b)=>{assert(b>0n,'den');return a/b+(a%b>0n?1n:0n)},floor=(a,b)=>-ceil(-a,b);
const frac=s=>s.split('/').map(bi);
function dec(v){const text=String(v),m=/^(-?)(\d+)(?:\.(\d+))?$/.exec(text);assert(m,'literal decimal');let f=m[3]||'',n=bi(m[2]+f)*(m[1]?-1n:1n);return [n,10n**bi(f.length)]}
function local(s){
const {w,h,cap,mode}=s,n=w*h,b=cap+1,stride=Array.from({length:n},(_,i)=>b**i),dim=BigInt(b)**BigInt(n);
const edges=[];for(let a=0;a<n;a++)for(let c=a+1;c<n;c++)if(Math.abs(a%w-c%w)+Math.abs(Math.floor(a/w)-Math.floor(c/w))===1)edges.push([a,c]);
assert(s.q.length===s.nnz&&s.q.length<=16315&&s.q.length*(2*edges.length+n)<=500000,'pre-score visit cap');
const m=new Map, scale=fac[cap]**BigInt(n);let rankMin=cap*n,rankMax=0,maxPair=0,triples=0,triplesOcc=0;
for(let [key,value]of s.q){let q=bi(value);assert(Number.isSafeInteger(key)&&key>=0&&bi(key)<dim&&q>0n&&!m.has(key),'literal positive q');let o=stride.map(p=>Math.floor(key/p)%b),r=o.reduce((a,b)=>a+b,0),f=o.reduce((a,k)=>a*fac[k],1n),d=o.reduce((a,k)=>a+k*(k-1)/2,0);assert(scale%f===0n,'factorial integral');let wt=mode==='inverse'?scale/f:f;m.set(key,{q,o,r,f,d,wt});rankMin=Math.min(rankMin,r);rankMax=Math.max(rankMax,r);maxPair=Math.max(maxPair,d);let t=o.filter(x=>x===3).length;if(t){triples++;triplesOcc+=t}}
const N=zero(cap*n+1),D=N.slice(),K=N.slice(),B=Array.from({length:n},()=>N.slice());let transitions=0,localB=0,legalHop=0,legalRaise=0;
for(let [key,z]of m){const {q,o,r,d,wt}=z;let v=q*q*wt;N[r]+=v;D[r]+=bi(d)*v;
for(let [a,c]of edges)for(let [i,j]of [[a,c],[c,a]]){if(!o[i]||o[j]===cap)continue;legalHop++;let t=m.get(key-stride[i]+stride[j]);if(!t)continue;assert(t.r===r,'charge');let f=mode==='inverse'?bi(o[i])*wt:bi(o[j]+1)*wt,rev=mode==='inverse'?bi(t.o[j])*t.wt:bi(t.o[i]+1)*t.wt;assert(f===rev,'factorial hop reverse');K[r]+=q*t.q*f;transitions++}
for(let i=0;i<n;i++){if(o[i]===cap)continue;legalRaise++;let t=m.get(key+stride[i]);if(!t)continue;assert(t.r===r+1,'rank raise');let f=mode==='inverse'?wt:bi(o[i]+1)*wt;assert(f===(mode==='inverse'?bi(t.o[i])*t.wt:t.wt),'factorial raise adjoint');B[i][r]+=q*t.q*f;localB++}
}
assert(legalHop+legalRaise<=500000,'legal cap');const H=N.map((_,i)=>84n*D[i]-5n*K[i]);
return {s:{id:s.id,w,h,cap,mode,nnz:m.size},edges,N,D,K,H,B,transitions,localB,legalHop,legalRaise,attemptedBound:m.size*(2*edges.length+n),rankMin,rankMax,maxPair,triples,triplesOcc}
}
function score(bank,L){const {s,edges,N,D,K,H,B}=bank,{w,h}=s,n=w*h,Ktot=L*L,M=Ktot/n;assert(L%w===0&&L%h===0&&M>=2&&Ktot<=400,'literal geometry/cap');
const conv=(a,b)=>{let c=zero(Math.min(Ktot+1,a.length+b.length-1));for(let i=0;i<a.length;i++)if(a[i])for(let j=0;j<b.length&&i+j<c.length;j++)if(b[j])c[i+j]+=a[i]*b[j];return c};
let P=[1n],ps={};for(let p=1;p<=M;p++){P=conv(P,N);if(p>=M-2)ps[p]=P}
const coeff=(a,b,k)=>{let v=0n;for(let i=0;i<a.length&&i<=k;i++)v+=a[i]*(b[k-i]||0n);return v};
const norm=ps[M][Ktot];assert(norm>0n,'normalization');const dn=bi(M)*coeff(D,ps[M-1],Ktot),ki=bi(M)*coeff(K,ps[M-1],Ktot);
let all=new Set,types=new Map,inside=0,outside=0,wraps=0,slot=(x,y)=>[Math.floor(x/w)+(L/w)*Math.floor(y/h),x%w+w*(y%h)];
for(let y=0;y<L;y++)for(let x=0;x<L;x++)for(let [dx,dy]of [[1,0],[0,1]]){let X=(x+dx)%L,Y=(y+dy)%L,a=x+L*y,c=X+L*Y,key=[Math.min(a,c),Math.max(a,c)].join();assert(!all.has(key),'unique torus edge');all.add(key);if(X<x||Y<y)wraps++;
let [t,i]=slot(x,y),[u,j]=slot(X,Y);if(t===u){assert(edges.some(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j)),'tile edge');inside++}else{outside++;let k=[Math.min(i,j),Math.max(i,j)].join();types.set(k,(types.get(k)||0)+1)}}
assert(all.size===2*Ktot&&inside===M*edges.length&&inside+outside===2*Ktot&&wraps===2*L,'all seams and wrap');
let ks=0n;for(let [tag,count]of types){let [i,j]=tag.split(',').map(Number);ks+=2n*bi(count)*coeff(conv(B[i],B[j]),ps[M-2],Ktot-1)}
let raw=84n*dn-5n*(ki+ks),local=84n*dn-5n*ki,seam=-5n*ks,den=5n*norm*bi(Ktot),tick=ceil(raw*S,den);assert(raw*S<=tick*den&&raw*S>(tick-1n)*den,'outward');
return {id:s.id,L,M,K:Ktot,nnz:s.nnz,transitions:bank.transitions,localB:bank.localB,legalHop:bank.legalHop,legalRaise:bank.legalRaise,attemptedBound:bank.attemptedBound,inside,outside,wraps,seamTypes:[...types],N:str(N),D:str(D),Kpoly:str(K),H:str(H),B:B.map(str),Norm:String(norm),Dnum:String(dn),Kinternal:String(ki),Kseam:String(ks),Local:String(local),Seam:String(seam),Hraw:String(raw),siteDen:String(den),siteUpper12:String(tick),siteLower12:String(floor(raw*S,den)),totalUpper12:String(ceil(raw*S,5n*norm)),rankMin:bank.rankMin,rankMax:bank.rankMax,maxPair:bank.maxPair,triples:bank.triples,triplesOcc:bank.triplesOcc}}
function run(sets,prior,old,source){
assert(sets.length===4,'fixed sets');let banks=new Map(sets.map(s=>[s.id,local(s)])),donor=[];for(let p of prior){let row=score(banks.get(p.id),p.L);for(let k of ['nnz','transitions','localB','inside','outside','N','H','B','Norm','Local','Seam','Hraw','siteUpper12','rankMin','rankMax','maxPair','triples','triplesOcc'])assert(JSON.stringify(row[k])===JSON.stringify(p[k]),'exact prior replay '+p.id+' '+p.L+' '+k);assert(JSON.stringify(row.seamTypes.slice().sort())===JSON.stringify(p.seamTypes.slice().sort()),'prior seam types');donor.push({id:p.id,L:p.L,siteUpper12:row.siteUpper12,exactFields:19});}
let target=[],comparisons=[];
for(let L of [12,20]){let src=source[L],N=L*L;assert(src.model==='BoseHubbard'&&src.lattice==='square'&&src.n_sites===N&&src.boundary==='P'&&src.params.t===1&&src.params.U===16.8&&src.params.N_b===N&&src.instance_id==='BoseHubbard/square_'+N+'_P_b'+N+'_U16.8','literal source');
let a=score(banks.get('cap4-2-old'),L),b=score(banks.get('cap2-4'),L),c=score(banks.get('cap3-4'),L),o=old[L];
for(let [x,y]of [['N','Z'],['D','D'],['Kpoly','K'],['Norm','norm'],['Dnum','Dnum'],['Kinternal','Kinternal'],['Kseam','Kseam']])assert(JSON.stringify(a[x])===JSON.stringify(o[y]),'exact historical comparator '+x);
assert(a.B.every((v,i)=>v.every((z,j)=>z===o.R[i][j])),'old charge polynomial');let [on,od]=frac(o.site);assert(on*bi(a.siteDen)===od*bi(a.Hraw),'old exact Rayleigh');
let [un,ud]=frac(o.siteUpper);assert(bi(a.siteUpper12)*ud===un*S,'old registered endpoint');
let ref=L===12?-543200000000n:-541820000000n,se=L===12?70000000n:40000000n,oldUp=bi(a.siteUpper12);assert(src.rows.some(x=>x.method==='VMC'&&(()=>{let [en,ed]=dec(x.energy),[sn,sd]=dec(x.sigma);return en*S===ref*ed*bi(N)&&sn*S===se*sd*bi(N)})()),'printed nominal');
let cn=bi(c.Hraw),cd=bi(c.siteDen),bn=bi(b.Hraw),bd=bi(b.siteDen);let exactGain=bi(a.Hraw)*cd-cn*bi(a.siteDen),gd=bi(a.siteDen)*cd;
let exactMatch=bn*cd-cn*bd,md=bd*cd;
const gLo=floor(exactGain*S,gd),gHi=ceil(exactGain*S,gd),mLo=floor(exactMatch*S,md),mHi=ceil(exactMatch*S,md),deficit=oldUp-ref;
comparisons.push({L,oldSiteUpper12:a.siteUpper12,matchedSiteUpper12:b.siteUpper12,candidateSiteUpper12:c.siteUpper12,actualGainTicks:[String(gLo),String(gHi)],matchedGainTicks:[String(mLo),String(mHi)],registeredConservativeGainTicks:String(oldUp-bi(c.siteUpper12)),nominalCenterTicks:String(ref),nominalSETicks:String(se),nominalDeficitTicks:String(deficit),requiredTenPercentTicks:String(ceil(deficit,10n)),primaryAbsolutePass:exactGain*S>=10000000000n*gd,primary10pctPass:10n*exactGain*S>=deficit*gd,matchedPass:exactMatch*S>=5000000000n*md,stretch2SEP:cn*S<=(ref+2n*se)*cd,remainingNominalDeficitTicks:String(bi(c.siteUpper12)-ref)});
target.push(a,b,c)}
return {donorReplay:donor,target,comparisons}}
if(typeof module!=='undefined')module.exports={run,local,score};

if(typeof require!=='undefined'&&require.main===module){
const fs=require('fs'),p=require('path'),crypto=require('crypto'),dir=process.argv[2],read=sha=>{const b=fs.readFileSync(p.join(dir,sha),'utf8'),buf=Buffer.from(b,'utf8'),actual=crypto.createHash('sha1').update(Buffer.from('blob '+buf.length+'\0')).update(buf).digest('hex');assert(actual===sha,'input SHA '+sha);return JSON.parse(b)};
const man=read('4de46b23c6dc9b4156faba9e169d2a54a4f644f8'),peer=read('c7ca6109e7b2027555d268e47b8cb4c53cc31204');assert(peer.author==='4de46b23c6dc9b4156faba9e169d2a54a4f644f8'&&peer.verdict==='PASS','prior exact peer');
const sets=man.chunksets.map(s=>({...s,mode:'inverse',q:s.parts.flatMap(read)}));const oldW=read('5791092267b23404bb7a95461a582016b184f549').find(s=>s.U===16.8);sets.push({id:'cap4-2-old',w:2,h:2,cap:4,mode:'direct',nnz:531,q:oldW.q.map((a,i)=>[i,a]).filter(x=>bi(x[1])>0n)});
const prior=read('aa180a1d667b25b076d1831dd4500ff2119534e0'),old={12:read('3b5871dddaf76bc31a20df24c74ae0c826583b23'),20:read('7d4a18bf60579777a9321a90e43891145cb6ccc9')},source={12:read('37f5a1e97e0ac2d8d43adf18e16b8c0cd5aa0b89'),20:read('9aa621220e0c9cf6efe1f42414ce2fccc9d5b375')};
console.log(JSON.stringify(run(sets,prior,old,source),null,2));
}
