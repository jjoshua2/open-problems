function peer(prior,peerPrior,kappa,a){
if(JSON.stringify(prior)!==JSON.stringify(peerPrior.arith))throw Error("prior rows");
const S=10n**36n,F=10n**24n,T=10n**12n,fd=(n,d)=>n/d-(n<0n&&n%d?1n:0n),cd=(n,d)=>-fd(-n,d),Q=(n,d=1n)=>[n,d],mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),sub=(a,b)=>Q(a[0]*b[1]-b[0]*a[1],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),fl=(a,p)=>fd(a[0]*p,a[1]),ce=(a,p)=>cd(a[0]*p,a[1]),lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
let kl=Q(BigInt(kappa.rows[0].kap[0]),4n*F),ku=Q(BigInt(kappa.rows[0].kap[1]),4n*F);
let d=sub(Q(56n,5n),Q(0n));let dg=sub(sub(mul(d,kl),Q(-7105686n*5n,1000000n)),Q(355688927058265n,T));if(fl(dg,T)!==46004373074755n)throw Error("diag");
const H=[];for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++)for(let z=-1;z<=1;z++)if(x*x+y*y+z*z<=1)H.push([x,y,z]);let free=[],stars=[];for(let q of [[1,0,0],[1,1,0]]){let q2=q.reduce((s,x)=>s+x*x,0),star=[];for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++)for(let z=-1;z<=1;z++)if(x*x+y*y+z*z===q2)star.push([x,y,z]);stars.push(star);let h={};for(let k of H){let v=k.map((x,i)=>x+q[i]),r=v.reduce((s,x)=>s+x*x,0);if(r<=1)continue;let e=r-k.reduce((s,x)=>s+x*x,0);h[e]=(h[e]||0)+2}free.push(h)}
let count=0,maxErr=0n,rows=[];for(let r of prior){let q2=BigInt(r.q.reduce((s,x)=>s+x*x,0)),edges=q2===1n?[1n,3n]:[2n,4n];for(let t of edges)for(let [gname,g] of [["sector",BigInt(r.gap)],["global",19849739493882n]])for(let arm of ["star","single","trace"]){let o=a.rows[count++],chi=BigInt(arm==="trace"?r.trace:r[arm].chi),I=mul(kl,Q(chi,2n*q2*S)),R=div(ku,Q(g,T)),inv=Q(1n,t*t),D=sub(sq(R),inv),N=sub(I,inv);if(D[0]<=0n)throw Error("domain");let l=N[0]<=0n?0n:fl(div(N,D),F);let old=BigInt(o.fraction);if(old>l||l-old>20n)throw Error("fraction "+count+" "+(l-old));maxErr=l-old>maxErr?l-old:maxErr;
if(o.channel!==(r.spin?"rawSpin":"charge")||o.q2!==String(q2)||o.weighted!==r.weighted||o.edge!==String(t)||o.gapName!==gname||o.arm!==arm||o.chi!==String(chi)||BigInt(o.inverse2)!==fl(I,F)||BigInt(o.maxInverse)!==ce(R,F)||o.pass!==(old*10n>=F)||BigInt(o.threshold[0])!==fl(mul(kl,Q(t)),T)||BigInt(o.threshold[1])!==ce(mul(ku,Q(t)),T))throw Error("field "+count);
rows.push({...o,exactDirectFloor:String(l),roundingLoss:String(l-old)})}}
return {count,maxErr:String(maxErr),free,stars,diagGap:String(fl(dg,T)),rows};}
function kappaAudit(){
const P=10n**50n,fd=(n,d)=>n/d-(n<0n&&n%d?1n:0n),cd=(n,d)=>-fd(-n,d);
function atan(n){let lo=0n,hi=0n;for(let j=0n;j<100n;j++){let d=(2n*j+1n)*n**(2n*j+1n),s=j%2n?-P:P;lo+=fd(s,d);hi+=cd(s,d)}hi+=cd(P,201n*n**201n);return[lo,hi]}
let a=atan(2n),b=atan(3n),p=[4n*(a[0]+b[0]),4n*(a[1]+b[1])];
// kappa³ =9π⁴/(2 N² rs⁶); rs=.2=1/5. κL=130773167904650/(4*1e12)
let D=4n*10n**12n,kl=130773167904650n,ku=130773167904674n;
if(kl**3n*2n*196n*P**4n>=9n*p[0]**4n*5n**6n*D**3n||ku**3n*2n*196n*P**4n<=9n*p[1]**4n*5n**6n*D**3n)throw Error("kappa");
return{pi:p.map(String),scale:String(P),kappa:[String(kl),String(ku),String(D)]}}

const fs=require('fs');const j=p=>JSON.parse(fs.readFileSync(p,'utf8'));console.log(JSON.stringify({kappa:kappaAudit(),peer:peer(j(process.argv[2]),j(process.argv[3]),j(process.argv[4]),j(process.argv[5]))},null,2));
