function rows(tdl,finite,prior){
const B=10n**12n,A=(x,m)=>{if(!x)throw Error(m)},C=(n,d)=>{A(n>=0n&&d>0n,'ceil');return(n+d-1n)/d},f=(x)=>{let [a,b]=String(x).split('/');if(!b){let [i,j='']=a.split('.');a=(i||'0')+j;b=String(10n**BigInt(j.length))}A(BigInt(a)*B%BigInt(b)===0n,'exact decimal');return BigInt(a)*B/BigInt(b)},mn=(x,y)=>x<y?x:y,mx=(x,y)=>x>y?x:y;
function isq(x){A(x>=0n,'sqrt');if(x<2n)return x;let l=0n,h=1n<<BigInt(Math.ceil(x.toString(2).length/2)+1);while(h-l>1n){let m=(h+l)/2n;if(m*m<=x)l=m;else h=m}return l}
function sqlo(n,d){return isq(n/d)}function sqhi(n,d){let s=isq(n/d);return s*s*d===n?s:s+1n}
function q(F,T,M){return sqlo(4n*F**3n*B**2n,4n*T*T*F+M*B*B)}
function wy(F,T,M){return sqlo(F**3n*B*B,4n*(16n*T*T*F+M*B*B))}
let out=[];for(let [r,isfinite] of [...tdl.map(x=>[x,false]),...finite.map(x=>[x,true])]){
let T=f(r.T),U=isfinite?B/40n:f(r.id.match(/_U([^_]+)_/)[1]),g=isfinite?353553390593n:B/10n,w=isfinite?B/2n:B/4n,F=BigInt(isfinite?r.kCrossLower:r.crossL),drow=prior.find(x=>f(x.T)===T&&f(x.U)===U&&(isfinite?x.L===32:x.L==='TDL')),dU=drow?f(drow.D_upper):B/2n,dL=drow?f(drow.D_lower):0n;
let X2=B+C(2n*T*B,w)+C(8n*g*g*dU,w*w),X=sqhi(X2*B,1n),M=55435n*B/1000n+C(9657n*U,1000n)+C(8481n*g*X,1000n*B),old=80n*B+12n*U+C(12n*g*X,B);
let qL=q(F,T,M),oldQ=q(F,T,old),wyL=wy(F,T,M),oldWY=wy(F,T,old),d=dL>B/4n?dL:dU<B/4n?dU:B/4n,FU=mn(2n*B,sqhi(32n*d*(B/2n-d),1n)),qU=C(FU*B,T),wyU=C(FU*B,8n*T);
let high=F?sqhi(2n*M*B*B,F):null,oldHigh=F?sqhi(2n*old*B*B,F):null;
let bandLow=F&&isfinite?mx(F/16n,sqlo(F*T,8n)):null,bandHigh=F&&isfinite?sqhi(4n*M*B*B,F):null;
A(F<=FU&&qL<=qU&&wyL<=wyU,'bounds');
out.push({id:r.id,finite:isfinite,T:r.T,FL:F,FU,X2U:X2,M3U:M,unweightedM3U:old,QFIL:qL,QFIU:qU,oldQFIL:oldQ,WYL:wyL,WYU:wyU,oldWYL:oldWY,halfFsumUpper:high,oldHalfFsumUpper:oldHigh,closedHalfBandLow:bandLow,closedHalfBandHigh:bandHigh,QFIstrict:qL>oldQ,WYstrict:wyL>oldWY,depthNonwin:qL<=B})}
let comparisons=[];for(let id of new Set(out.map(x=>x.id))){let rr=out.filter(x=>x.id===id);for(let i=0;i<rr.length;i++)for(let j=i+1;j<rr.length;j++){let a=rr[i],b=rr[j];comparisons.push({id,low:a.T,high:b.T,QFIGap:a.QFIL-b.QFIU,WYGap:a.WYL-b.WYU,oldQFIGap:a.oldQFIL-b.QFIU,oldWYGap:a.oldWYL-b.WYU})}}
return JSON.parse(JSON.stringify({out,comparisons,counts:{rows:out.length,positive:out.filter(x=>x.FL>0n).length,QFIstrict:out.filter(x=>x.QFIstrict).length,WYstrict:out.filter(x=>x.WYstrict).length,depthNonwin:out.filter(x=>x.depthNonwin).length,QFIContrasts:comparisons.filter(x=>x.QFIGap>0n).length,WYContrasts:comparisons.filter(x=>x.WYGap>0n).length,oldWYContrasts:comparisons.filter(x=>x.oldWYGap>0n).length,oldQFIContrasts:comparisons.filter(x=>x.oldQFIGap>0n).length,comparisons:comparisons.length}},(_,x)=>typeof x==='bigint'?String(x):x))}

if(typeof require!=='undefined'&&require.main===module)console.log(JSON.stringify(rows(...process.argv.slice(2).map(x=>JSON.parse(require('fs').readFileSync(x,'utf8')))),null,2))
