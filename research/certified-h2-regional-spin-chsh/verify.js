function verify(P,source,ledger){
const gcd=(a,b)=>{a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a||1n},Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let d=gcd(a,b);return[a/d,b/d]},p=s=>Q(...String(s).split('/')),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>Q(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],fmt=a=>a.join('/'),assert=(x,m)=>{if(!x)throw Error(m||'assert')};
function fl(a,d=10n**12n){let n=a[0]*d;return Q(n>=0n?n/a[1]:-((-n+a[1]-1n)/a[1]),d)}const ce=(a,d)=>neg(fl(neg(a),d));
function isqrt(n){let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
const G=10n**40n,rt=Q(isqrt(2n*G*G),G),rtHi=add(rt,Q(1,G));assert(cmp(mul(rt,rt),Q(2))<=0n&&cmp(mul(rtHi,rtHi),Q(2))>0n);
// Direct 6-mode fixed2 CAR test, A,B,outside. Local spin observables vanish outside one-particle region.
// Y=i*real skew; return real coefficient of i. The continuum analogue acts identity on spatial multiplicity.
const pop=x=>{let n=0;while(x){n++;x&=x-1}return n},states=Array.from({length:64},(_,i)=>i).filter(x=>pop(x)===2),idx=new Map(states.map((x,i)=>[x,i])),N=states.length,M=()=>Array.from({length:N},()=>Array(N).fill(0)),sgn=(x,i)=>pop(x&((1<<i)-1))%2?-1:1;
function op(r,k){let A=M(),u=2*r,v=u+1;for(let [j,x]of states.entries()){if(pop(x&(3<<u))!==1)continue;if(k==='z'){A[j][j]=(x>>u&1)?1:-1;continue;}let from=(x>>u&1)?u:v,to=from===u?v:u,y=x^(1<<from),z=y^(1<<to),s=sgn(x,from)*sgn(y,to);if(k==='iy')s*=from===u?1:-1;A[idx.get(z)][j]=s;}return A}
const matmul=(a,b)=>a.map((r,i)=>r.map((_,j)=>r.reduce((s,x,k)=>s+x*b[k][j],0))),scale=(a,c)=>a.map(r=>r.map(x=>x*c)),sum=(a,b)=>a.map((r,i)=>r.map((x,j)=>x+b[i][j])),same=(a,b)=>a.every((r,i)=>r.every((x,j)=>x===b[i][j])),A=['x','iy','z'].map(k=>op(0,k)),B=['x','iy','z'].map(k=>op(1,k)),cross=A.map((a,i)=>matmul(a,B[i]));
for(let a of A)for(let b of B)assert(same(matmul(a,b),matmul(b,a)),'even regional CAR commute');
let Bell=scale(sum(cross[0],cross[2]),-2),SpinDot=sum(sum(cross[0],scale(cross[1],-1)),cross[2]); // 4 S_A·S_B
const sing=Array(N).fill(0);sing[idx.get((1<<0)|(1<<3))]=1;sing[idx.get((1<<1)|(1<<2))]=-1;
function action(a,v){return a.map(r=>r.reduce((s,x,j)=>s+x*v[j],0))}
assert(action(Bell,sing).every((v,i)=>v===4*sing[i])&&action(SpinDot,sing).every((v,i)=>v===-3*sing[i]));
let ab=idx.get((1<<0)|(1<<3));assert(Bell[ab][ab]===2&&SpinDot[ab][ab]===-1,'separable control');
for(let [i,x]of states.entries())if(pop(x&3)!==1||pop(x&12)!==1)assert(Bell.every(r=>r[i]===0)&&SpinDot.every(r=>r[i]===0)&&cross.every(a=>a.every(r=>r[i]===0)));
let rows=[];
for(let r of P){let s=source.find(x=>x.id===r.id),o=JSON.parse(s.raw),R=Q(o.params.R),l=ledger.lines.find(x=>x.startsWith(r.id+','));assert(s.pin===s.live&&o.instance_id===r.id&&o.n_sites===2&&o.boundary==='O'&&o.params.basis==='none'&&o.params.N_up===1&&o.params.N_dn===1&&cmp(p(l.split(',')[2]),p(r.E0_lower))===0n);
let cases=r.radii.map(a=>({region:'balls',radius:a.radius,lower:a.ground_all_single_lower,old:a.old_same_radius_all}));cases.push({region:'halfspaces',radius:null,lower:r.ground_opposite_halfspace_lower,old:null});
for(let c of cases){if(c.region==='balls')assert(cmp(mul(Q(2),p(c.radius)),R)<=0n);let L=p(c.lower),bell=mul(mul(Q(2),rt),L),st=cmp(mul(Q(2),mul(L,L)),Q(1))>0n,old=c.old===null?null:cmp(mul(Q(2),mul(p(c.old),p(c.old))),Q(1))>0n;assert(cmp(L,Q(0))>0n&&cmp(L,Q(1))<=0n&&st===(cmp(bell,Q(2))>0n));
rows.push({id:r.id,region:c.region,radius:c.radius,oneEachLower:fmt(L),regionalSpinDotUpper:fmt(ce(mul(Q(-3,4),L))),regionalZPauliCorrelationUpper:fmt(neg(L)),CHSHLower:fmt(fl(bell)),strict:st,oldSameRadiusBellSufficient:old,rescue:st&&old===false,conditionalSpinSingletProbability:'1'});
}}
return{rows,counts:{rows:rows.length,strict:rows.filter(r=>r.strict).length,nonwins:rows.filter(r=>!r.strict).length,rescues:rows.filter(r=>r.rescue).length,oldMatched:rows.filter(r=>r.oldSameRadiusBellSufficient!==null).length},controls:{directCARstates:N,conditionalSinglet:true,productScaledCHSH:'2',sameRegionOrOutside:'zero products',classicalBound:'2'}};
}
if(typeof require!=='undefined'&&require.main===module){const fs=require('fs');console.log(JSON.stringify(verify(...process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')))),null,2))}
