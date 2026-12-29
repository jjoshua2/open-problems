function audit(input,row){
const Q=65536,S=10n**24n,T=10n**12n,b=BigInt(row.h2),L=row.h2===4?-34582715283076n:-50468740081122n,G=row.h2===4?385921219898n:3440352905442n;
const assert=(v,m)=>{if(!v)throw Error(m)};
let f=new Int32Array(Q),canonical=new Int32Array(Q),perms=[],edges=[];
for(let j=0;j<16;j++)for(let i=j+1;i<16;i++)if(Math.abs(j%4-i%4)+Math.abs((j>>2)-(i>>2))===1)edges.push((1<<i)+(1<<j));
for(let a=0;a<2;a++)for(let c=0;c<2;c++)for(let t=0;t<2;t++)perms.push(Array.from({length:16},(_,i)=>{let x=i%4,y=i>>2;if(t)[x,y]=[y,x];return (a?3-x:x)+4*(c?3-y:y)}));
for(let i=0;i<Q;i++){let w=0;for(let j=0;j<16;j++)w+=(i>>j)&1;f[i]=16-2*w;canonical[i]=Math.min(...perms.map(p=>p.reduce((z,k,j)=>z+(((i>>j)&1)<<k),0)))}
let ids=Array.from(new Set(canonical)).sort((a,b)=>a-b);assert(ids.length===8548&&edges.length===24,'census');let map=new Map(ids.map((x,j)=>[x,j])),q=Array.from(canonical,x=>BigInt(input.q[map.get(x)]));
let hq=Array(Q).fill(0n),zq=Array(Q).fill(0n),N=0n,H=0n,H2=0n,X=0n,X2=0n,Z2=0n,e=0,o=0,links=0;
for(let i=0;i<Q;i++){let odd=((16-f[i])/2)%2;if(odd){assert(q[i]===0n,'odd');o++;continue} e++;assert(q[i]>0n,'even');let s=q[i],r=BigInt(f[i]),w=s*s;N+=w;X+=r*w;X2+=r*r*w;hq[i]-=b*r*s;H-=b*r*w;for(let m of edges){let j=i^m;hq[j]-=2n*s;if(i<j){H-=4n*s*q[j];links++}}for(let j=0;j<16;j++)zq[i^(1<<j)]+=s}
let hdot=0n;for(let i=0;i<Q;i++){hdot+=q[i]*hq[i];H2+=hq[i]**2n;Z2+=zq[i]**2n}assert(H===hdot&&links===393216&&e===32768&&o===32768,'action');for(let [k,v] of Object.entries({N,H,H2,X,X2,Z2}))assert(v===BigInt(row[k]),k);
let D=2n*L*N-H*T,R=H2*N-H*H,A=BigInt(row.angle),g=BigInt(row.evenGapTicks);assert(D>0n&&R>=0n&&A*A*D*D>=R*T*T*S*S,'angle');assert(g>0n&&g*2n*N<=D,'evengap');assert(BigInt(row.globalGapTicks)===G,'global');
let [m0l,m0u]=row.m0.map(BigInt),[m1l,m1u]=row.m1.map(BigInt),v=BigInt(row.varUpper),[zl,zu]=row.longitudinal.map(BigInt),xu=BigInt(row.transverseUpper),gu=BigInt(row.genericUpper),rat=BigInt(row.ratioLower),gr=BigInt(row.exactGapRatioLower);
assert(m0l>0n&&m0l*N<=Z2*S-256n*A*N&&m0u*N>=Z2*S+256n*A*N,'m0');assert(m1l>0n&&m1l*N<=b*(X*S-32n*A*N)&&m1u*N>=b*(X*S+32n*A*N),'m1');
let V=X2*N-X*X,absX=X<0n?-X:X;assert(v*N*N>=V*S+(16n*N+absX)**2n*A,'variance');
assert(zl*m1u*m1u<=m0l**3n&&zu*G*G>=m0u*T*T,'z');assert(xu*g*g>=v*T*T&&gu*G*G>=v*T*T,'x');
assert(rat*xu<=zl*S&&rat>10n*S&&gr*G*G<=g*g*S&&gr>2n*S,'gates');
return {h2:row.h2,edges:edges.length,orbits:ids.length,even:e,odd:o,links,N:String(N),H:String(H),H2:String(H2),X:String(X),X2:String(X2),Z2:String(Z2),angleSlack:String(A*A*D*D-R*T*T*S*S),evenGapSlack:String(D-2n*N*g),varianceSlack:String(v*N*N-V*S-(16n*N+absX)**2n*A),allExactChecks:'PASS'};
}
if(typeof module!=='undefined'&&require.main===module){const fs=require('fs'),r=f=>JSON.parse(fs.readFileSync(f));console.log(JSON.stringify([audit(r('h2.json'),r('rows.json')[0]),audit(r('h35.json'),r('rows.json')[1])],null,2))}
