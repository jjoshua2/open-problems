function independent(prior){
const S=10n**80n,F=10n**36n,T=10n**12n,O=10n**18n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),gcd=(a,b)=>{if(a<0n)a=-a;while(b){let t=a%b;a=b;b=t}return a},R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let d=gcd(a,b);return[a/d,b/d]},plus=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>plus(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],min=(a,b)=>cmp(a,b)<0n?a:b,one=R(1);
function root(n){let l=0n,u=1n<<BigInt((n.toString(2).length+2)>>1);while(u-l>1n){let m=(l+u)>>1n;if(m*m<=n)l=m;else u=m}return l}
function su(a){let x=root(a[0]*F*F/a[1]);return R(x*x*a[1]===a[0]*F*F?x:x+1n,F)}
let fact=[1n];for(let i=1;i<=8;i++)fact.push(fact[i-1]*BigInt(i));let bin=(n,k)=>fact[n]/(fact[k]*fact[n-k]),sum=a=>a.reduce(plus,R(0)),P=[R(5,16),R(5,8),R(1,2),R(1,6)];
function expU(x){let y=R(x,64),term=one,z=one;for(let k=1;k<=100;k++){term=mul(term,div(y,R(k)));z=plus(z,k%2?neg(term):term)}let u=ce(z[0]*S,z[1]);for(let k=0;k<6;k++)u=ce(u*u,S);return R(u,S)}
// polynomial integral after shift, positive terms: int_A∞ e^-2x (x-A)^d P(x) dx /e^-2A
function polyShift(A,d){let terms=[];for(let i=0;i<=3;i++)for(let j=0;j<=i;j++)terms.push(mul(P[i],R(bin(i,j)*BigInt(A)**BigInt(i-j)*fact[j+d],2n**BigInt(j+d+1))));return mul(R(2),sum(terms))}
if(cmp(polyShift(0,0),one)||cmp(polyShift(0,2),R(2)))throw Error("normalization");
function prolatePoly(k,r){return sum(Array.from({length:k+1},(_,j)=>R(bin(k,j)*fact[j],BigInt(r)**BigInt(j+1))))}
const tick=a=>String(ce(a[0]*O,a[1]));
let out=[];for(let p of prior){let r=p.R,L=R(p.source_L[0],T),U=R(p.source_U[1],T),B=R(p.otherSpatialPole,T),gap=sub(B,U),e=expU(r),s=mul(e,plus(plus(one,R(r)),R(r*r,3))),s2=sq(s),EH=plus(R(-1),plus(mul(plus(one,R(1,r)),s2),mul(R(2),mul(s,e)))),eps2=div(sub(EH,L),sub(B,L)),d2=mul(R(2),eps2),eps=su(eps2),d=su(d2);
let MM=mul(mul(R(BigInt(r)**5n,8n),e),sub(prolatePoly(4,r),mul(R(1,3),prolatePoly(2,r)))),cross=mul(R(2),mul(s,MM)),SP=plus(R(2),cross),KP=plus(R(2,3),mul(R(4),s2)),ks=[];
for(let eta of [R(1,4),R(1,2),R(3,4)]){let coeff=plus(sub(U,R(1,r)),div(R(4),eta)),td=div(plus(sub(EH,L),mul(coeff,d2)),sub(one,eta));ks.push({eta:eta.join("/"),pe:mul(R(2),su(td))})}
let ramps=[];for(let A=3;A<=8;A++){let e=expU(2*A),Ppsi=min(one,plus(mul(e,polyShift(A,0)),s2)),Rpsi=plus(mul(e,polyShift(A,2)),cross),Pg=min(one,min(plus(Ppsi,eps),sq(plus(su(Ppsi),d)))),ed=plus(plus(mul(R(A),d),su(div(Pg,gap))),su(Rpsi)),Sg=sq(plus(su(SP),ed)),moment=div(mul(R(2),Sg),gap);ramps.push({A,ed,Sg,moment})}
let rows=[];for(let k of ks)for(let a of ramps)for(let t of [R(1),R(3,2),R(2)]){let rt2=plus(sub(SP,mul(R(2),t)),mul(sq(t),KP)),rt=plus(plus(su(rt2),a.ed),mul(t,k.pe)),val=mul(R(2),plus(sub(mul(mul(R(2),t),a.Sg),sq(t)),div(sq(rt),gap)));rows.push({a:a.A,eta:k.eta,t:t.join("/"),upperTick:tick(val)})}
let best=rows.reduce((a,b)=>BigInt(a.upperTick)<BigInt(b.upperTick)?a:b),bestM=ramps.map(a=>({a:a.A,tick:tick(a.moment)})).reduce((a,b)=>BigInt(a.tick)<BigInt(b.tick)?a:b);
out.push({r,S:tick(s),Mup:tick(MM),SP:tick(SP),KP:tick(KP),Ehi:tick(EH),d:tick(d),ks:ks.map(k=>({eta:k.eta,p:tick(k.pe)})),ramps:ramps.map(a=>({a:a.A,errTick:tick(a.ed),momentTick:tick(a.moment)})),rows,best,bestM})}return out}return independent;