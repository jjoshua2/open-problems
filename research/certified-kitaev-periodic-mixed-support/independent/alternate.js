function alternate(A,R){
const ok=(a,b)=>{if(!a)throw Error(b)},gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function Q(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let d=gcd(a,b);return[a/d,b/d]}
function P(s){s=String(s);if(s.includes('/'))return Q(...s.split('/'));if(s.includes('.')){let [a,b]=s.split('.');return Q((a||'0')+b,10n**BigInt(b.length))}return Q(s)}
const add=(a,b)=>Q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),C=(a,b)=>a[0]*b[1]-b[0]*a[1],sq=a=>mul(a,a),min=(a,b)=>C(a,b)<0n?a:b,z=Q(0),one=Q(1),D=10n**12n;
function upper(a){ok(C(a,z)>=0n,'root sign');let n=a[0]*D*D/a[1],x=1n<<BigInt(Math.ceil(n.toString(2).length/2));if(n===0n)return Q(1,D);for(;;){let y=(x+n/x)>>1n;if(y>=x){ok(x*x<=n&&(x+1n)**2n>n,'newton');return Q(x+1n,D)}x=y}}
let figure=[[[17,10],[19,8],[9,1],[11,12],[13,14],[7,6],[0,5],[2,3],[15,16],[4,18],[21,20],[23,22]],[[22,11],[10,9],[8,7],[1,0],[12,2],[13,20],[14,15],[3,4],[6,23],[5,21],[16,17],[18,19]],[[10,11],[8,9],[1,2],[12,13],[7,14],[6,0],[3,15],[16,23],[5,4],[22,21],[18,17],[20,19]]];
function anti(a,b){let [x,z]=a,[X,Z]=b;return ((x&Z)^(z&X)).toString(2).replace(/0/g,'').length%2===1}
function str(pairs){let x=0n,z=0n;for(let [i,c] of pairs){let m=1n<<BigInt(i);if(c!==2)x^=m;if(c!==0)z^=m}return[x,z]}
let geom=[],checks=0,strict=0,positive=0;
for(let a of A){let n=a.N/2,G=Array.from({length:a.N},()=>Array(3).fill(-1)),edges=[];
function edge(i,j,c){ok(G[i][c]===-1&&G[j][c]===-1,'degree');G[i][c]=j;G[j][c]=i;edges.push([i,j,c])}
if(a.id==='hex24'){for(let c=0;c<3;c++)for(let [i,j]of figure[c])edge(i,j,c)}else{let ix=(i,j)=>((i+a.L)%a.L)*a.M+(j+a.M)%a.M;for(let x=0;x<a.L;x++)for(let y=0;y<a.M;y++){let i=ix(x,y);edge(i,n+ix(x-1,y),0);edge(i,n+ix(x,y-1),1);edge(i,n+i,2)}}
let side=Array(a.N).fill(-1),queue=[0];side[0]=0;while(queue.length){let i=queue.pop();ok(new Set(G[i]).size===3&&G[i].every(j=>j>=0),'distinct neighbors');for(let j of G[i]){if(side[j]<0){side[j]=1-side[i];queue.push(j)}else ok(side[j]!==side[i],'bipartite')}}ok(side.filter(x=>x===0).length===n&&side.filter(x=>x===1).length===n,'side count');
let faceMap=new Map;for(let i=0;i<a.N;i++){let path=[i],seq=[0,1,2,0,1,2],v=i;for(let c of seq){v=G[v][c];path.push(v)}ok(v===i&&new Set(path.slice(0,-1)).size===6,'colored hex');let key=path.slice(0,-1).sort((x,y)=>x-y).join(','); // sort mutates copy only
let W=str(path.slice(0,-1).map((site,k)=>[site,3-seq[k]-seq[(k+5)%6]]));if(faceMap.has(key))ok(faceMap.get(key).every((x,j)=>x===W[j]),'face consistency');else faceMap.set(key,W)}
// fixed color cyclic direction from all vertices enumerates each true hex via rotations by 3, hence possibly duplicate keys: n expected.
ok(faceMap.size===n,'face census '+faceMap.size);let faces=[...faceMap.values()],Wtests=0,stars=0,mixed=0,flipCounts={};
for(let [i,j,c] of edges)for(let W of faces){ok(!anti(W,str([[i,c],[j,c]])),'bond-flux');Wtests++}
for(let i=0;i<a.N;i++){let B=G[i].map((j,c)=>str([[i,c],[j,c]]));for(let c=0;c<3;c++){let m=[0,1,2].filter(d=>d!==c).map(d=>str([[i,c],[G[i][c],d]])),s=[...B,...m];for(let k=0;k<5;k++)for(let l=k+1;l<5;l++){ok(anti(s[k],s[l]),'anticomm');stars++}for(let O of m){let flips=faces.filter(W=>anti(W,O)).length;ok(flips>0,'no flux flip');mixed++;flipCounts[flips]=(flipCounts[flips]||0)+1}}}
geom.push({id:a.id,edges:edges.length,faces:faces.length,stars,mixed,Wtests,flipCounts});
let L=P(a.Lower),U=P(a.Upper),g=P(a.gap);for(let row of R.rows.filter(r=>r.id===a.id)){let d=P(row.rawDeltaPerSite),E=add(U,mul(Q(a.N),d)),q=div(mul(Q(-2),E),Q(a.N)),q2=sq(q),s=upper(sub(Q(6),mul(Q(2),q2))),rad=sub(one,div(q2,Q(3))),pairLow=sub(q,upper(Q(2))),lo=div(sub(q,s),Q(3)),hi=div(add(q,s),Q(3)),mix=upper(rad),pair=upper(sub(one,div(q2,Q(9)))),bad=min(one,div(sub(E,L),sub(add(U,g),L))),fid=C(bad,Q(1,2))<0n?min(one,mul(Q(2),upper(mul(bad,sub(one,bad))))):one,old=min(pair,fid),final=min(old,mix),
fields={rawBudget:E,q,energyBoxLower:sub(q,Q(2)),pairwiseLower:pairLow,anisotropyUpper:upper(mul(Q(2),rad)),energyBoxAnisotropy:min(Q(2),sub(Q(3),q)),mixedJointNormUpper:mix,pairwiseMixedUpper:pair,badFluxProbabilityUpper:bad,fidelityMixedUpper:fid,bestPriorComparator:old,finalMixedUpper:final};
ok(C(q,one)>0n&&C(q2,Q(3))<0n,'range');for(let[k,v]of Object.entries(fields))ok(C(P(row[k]),v)===0n,k);ok(C(P(row.BRange[0]),lo)===0n&&C(P(row.BRange[1]),hi)===0n,'component');ok(C(lo,pairLow)>0n&&C(pairLow,fields.energyBoxLower)>0n&&C(fields.anisotropyUpper,fields.energyBoxAnisotropy)<0n,'direction strict');
let hit=C(final,old)<0n,pos=C(lo,z)>0n;ok(hit===row.strictMixed&&pos===row.positiveAllOrientations,'flags');strict+=hit?1:0;positive+=pos?1:0;checks++;
}}
return{geom,checks,strict,positive,nonwins:checks-strict}}
