'use strict';const fs=require('fs'),crypto=require('crypto');function raw(p,sha){let b=fs.readFileSync(p);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==sha)throw Error('input SHA '+p);return b}function read(p,h){return JSON.parse(raw(p,h))}
function physical(N,r10){
let S=10n**45n,fl=(n,d)=>{let x=n/d;return n<0n&&n%d?x-1n:x},ce=(n,d)=>-fl(-n,d);
function atan(k){let lo=0n,hi=0n;for(let j=0;j<80;j++){let den=BigInt(2*j+1)*BigInt(k)**BigInt(2*j+1),sign=j%2?-1n:1n;lo+=fl(sign*S,den);hi+=ce(sign*S,den)}let tail=ce(S,161n*BigInt(k)**161n);return[lo,hi+tail]}
let a=atan(5),b=atan(239),pi=[16n*a[0]-4n*b[1],16n*a[1]-4n*b[0]];
function cub(x){let low=0n,high=10n*S;while(high-low>1n){let m=(low+high)/2n; if(m**3n*3n<=4n*BigInt(N)*x*S*S)low=m;else high=m}return[low,high]}
let Ll=fl(cub(pi[0])[0]*BigInt(r10),10n),Lu=ce(cub(pi[1])[1]*BigInt(r10),10n);
let k=[fl(2n*pi[0]**2n*S,Lu**2n),ce(2n*pi[1]**2n*S,Ll**2n)],v=[fl(S**3n,pi[1]*Lu),ce(S**3n,pi[0]*Ll)],self=[fl(-BigInt(N)*2837297480n*S*S,2000000000n*Ll),ce(-BigInt(N)*2837297479n*S*S,2000000000n*Lu)];return{S:String(S),k:k.map(String),v:v.map(String),self:self.map(String),L:[String(Ll),String(Lu)],pi:pi.map(String)}
}
function audit7(M,old,full,z,physical){
const gcd=(a,b)=>{a=a<0n?-a:a;while(b){let t=a%b;a=b;b=t}return a},fl=(n,d)=>{let x=n/d;return n<0n&&n%d?x-1n:x},ce=(n,d)=>-fl(-n,d),W=M.W.map(BigInt),T=M.T.map(BigInt),d=W.length;
let D=1n;for(let r of M.M)for(let x of r)for(let k of Object.keys(x)){let v=BigInt(k);D=D/gcd(D,v)*v}
let A=M.M.map(r=>r.map(x=>Object.entries(x).reduce((s,[k,v])=>s+D/BigInt(k)*BigInt(v),0n)));for(let i=0;i<d;i++)for(let j=0;j<i;j++)if(A[i][j]!==A[j][i])throw Error('symmetry');
function exact(q,rs){q=q.map(BigInt);let Z=0n,K=0n,X=0n;for(let i=0;i<d;i++){let qq=q[i]**2n;Z+=W[i]*qq;K+=T[i]*qq;X+=A[i][i]*qq;for(let j=0;j<i;j++)X+=2n*A[i][j]*q[i]*q[j]}let g=gcd(X,D),p=physical(7,rs*10),S=BigInt(p.S),lo=BigInt(p.k[0])*K*D+BigInt(p.v[X>=0n?0:1])*X+BigInt(p.self[0])*Z*D,hi=BigInt(p.k[1])*K*D+BigInt(p.v[X>=0n?1:0])*X+BigInt(p.self[1])*Z*D,den=S*Z*D;return{Z:String(Z),T:String(K),X:[String(X/g),String(D/g)],E:[String(fl(lo*10n**12n,den)),String(ce(hi*10n**12n,den))]}}
let rows=[];
for(let o of z.rows){let b=old.find(x=>x.id==='14tr64'&&x.tag===o.rs&&x.target===o.rs),truth=exact(full.find(x=>x.rs===o.rs).q,o.rs);let E={};function match(a,e){for(let k of ['Z','T','X'])if(JSON.stringify(a[k])!==JSON.stringify(e[k]))throw Error('exact '+k);if(BigInt(a.E[0])<BigInt(e.E[0])||BigInt(a.E[1])>BigInt(e.E[1]))throw Error('enclosure')}
match(truth,o.truth);for(let [name,e]of Object.entries(o.out)){if(e.q.slice(0,132).join()!==b.q.join())throw Error('base changed');let a=exact(e.q,o.rs);match(a,e);E[name]=a.E}
let den=BigInt(o.out.base.E[1])-BigInt(o.truth.E[0]);if(den<=0n)throw Error('den');let ratios={};for(let [name,e]of Object.entries(o.out)){let rr=fl((BigInt(o.out.base.E[0])-BigInt(e.E[1]))*10n**9n,den);if(String(rr)!==o.ratios[name])throw Error('ratio');ratios[name]=String(rr)}
// independently exact quadratic denominator predictor using midpoint directed 45-digit constants
let q=b.q.map(BigInt),p=physical(7,o.rs*10),k=BigInt(p.k[0])+BigInt(p.k[1]),v=BigInt(p.v[0])+BigInt(p.v[1]),Z=0n,K=0n,X=0n;for(let i=0;i<132;i++){Z+=W[i]*q[i]**2n;K+=T[i]*q[i]**2n;for(let j=0;j<132;j++)X+=q[i]*q[j]*A[i][j]}let ee=k*D*K+v*X,ps=[];for(let i=132;i<d;i++){let de=(k*D*T[i]+v*A[i][i])*Z-W[i]*ee;if(de<=0n)throw Error('denominator');let R=0n;for(let j=0;j<132;j++)R+=A[i][j]*q[j];ps.push(Number(-v*R*Z)/Number(de))}let max={};for(let [name,scale]of [['raw',1],['oldAlpha',.9326546501153107],['newAlpha',.9427947993675498]])max[name]=Math.max(...ps.map((x,i)=>Math.abs(Math.trunc(scale*x)-Number(o.out[name].q[132+i]))));rows.push({rs:o.rs,truth,E,ratios,max})}
return{D:String(D),rows}
}
const m=read('matrix.json','181bd1c73d3ddfb855dd13131dec99cc8476a9a0'),o=read('prior-rows.json','e3b8ee23ff0f556fe8209bd34c31bf46a82067df'),q=read('optimized-q.json','6885b233cfd2de3f41605f63382386d1d4c21c90'),z=read('frozen.json','f3d42ba6e83170e68a56a2315975122b3630a9ff');console.log(JSON.stringify(audit7(m,o,q,z,physical),null,2));