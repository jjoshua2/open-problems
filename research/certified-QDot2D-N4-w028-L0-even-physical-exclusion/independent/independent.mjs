/* Independent fixed-Mz1 QDot N4 L0 reflection-even angular projector audit.
 * Generates S3 from particle positions, exact integer rank, real Gaussian moments,
 * exact digitwise cubic. Node: node independent.mjs
 */
const result=(()=>{const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){let t=a%b;a=b;b=t}return a||1n},Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},A=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),D=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),S=(a,b)=>A(a,[-b[0],b[1]]),str=a=>a.join('/'),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],fac=n=>{let v=1n;for(let i=2;i<=n;i++)v*=BigInt(i);return v},df=n=>{let v=1n;for(let i=n;i>0;i-=2)v*=BigInt(i);return v},key=a=>a.join(','),vec=k=>k.split(',').map(Number),zero=[0,0,0,0,0,0],unit=new Map([[key(zero),1n]]);
function put(m,k,v){let a=(m.get(k)||0n)+v;if(a)m.set(k,a);else m.delete(k)}
function add(a,b,c=1n){let r=new Map(a);for(let[k,v]of b)put(r,k,v*c);return r}
function mul(a,b){let r=new Map;for(let[k,v]of a)for(let[l,w]of b)put(r,key(vec(k).map((x,i)=>x+vec(l)[i])),v*w);return r}
function scale(a,c){return new Map([...a].map(([k,v])=>[k,v*c]).filter(([k,v])=>v))}
function pow(a,n){let r=unit;for(let i=0;i<n;i++)r=mul(r,a);return r}
function mono(i){let x=zero.slice();x[i]=1;return new Map([[key(x),1n]])}
const vars=Array.from({length:6},(_,i)=>mono(i)),lin=(v,off=0)=>v.reduce((r,x,i)=>add(r,vars[i+off],BigInt(x)),new Map);
const centered=[[6,2,1],[-6,2,1],[0,-4,1],[0,0,-3]];
const pr=[];for(let a=0;a<3;a++)for(let b=0;b<3;b++)if(a!==b){let c=3-a-b,p=[a,b,c],sg=(-1)**((a>b)+(a>c)+(b>c));let v=[centered[a].map((x,i)=>(x-centered[b][i])/6),centered[a].map((x,i)=>(x+centered[b][i]-2*centered[c][i])/6),[0,0,2]];if(v.flat().some(x=>!Number.isInteger(x)))throw Error('scaled permutation');pr.push({p,sg,v})}
function reflect(a){let r=new Map;for(let[k,v]of a){let x=vec(k);put(r,key([...x.slice(3),...x.slice(0,3)]),v)}return r}
function subst(m,p){let v=[...p.v.map(x=>lin(x)),...p.v.map(x=>lin(x,3))],r=unit;for(let i=0;i<6;i++)r=mul(r,pow(v[i],m[i]));return r}
function substPoly(m,p){let r=new Map;for(let[k,v]of m)r=add(r,subst(vec(k),p),v);return r}
function degree(d){let r=[];for(let i=0;i<=d;i++)for(let j=0;j<=d-i;j++)r.push([i,j,d-i-j]);return r}
function normalize(a){if(!a.size)return a;let f=[...a.values()].reduce(gcd),k=[...a.keys()].sort()[0];if(a.get(k)<0n)f=-f;return new Map([...a].map(([k,v])=>[k,v/f]))}
function rankCols(cols){let rows=[];for(let col of cols){let c=normalize(col);for(let r of rows){let p=[...r.keys()].sort()[0];if(c.has(p))c=normalize(add(scale(c,r.get(p)),r,-c.get(p)))}if(c.size)rows.push(c)}return rows}
let census=[],chosen=null;for(let d=0;d<=2;d++){let e=[],o=[],sign=[];for(let a of degree(d))for(let b of degree(d)){let p=new Map;for(let g of pr)p=add(p,subst([...a,...b],g),BigInt(g.sg));sign.push(p);e.push(add(p,reflect(p)));o.push(add(p,reflect(p),-1n))}let er=rankCols(e),or=rankCols(o),sr=rankCols(sign);census.push({d,columns:e.length,even:er.length,odd:or.length,sign:sr.length});if(d===2){if(er.length!==1)throw Error('rank');chosen=er[0]}}
const P=chosen;for(let g of pr)if(add(substPoly(P,g),P,-BigInt(g.sg)*16n).size)throw Error('sign');if(add(P,reflect(P),-1n).size)throw Error('reflection');
function lapComplex(p){let r=new Map;for(let[k,v]of p){let a=vec(k);for(let j=0;j<3;j++)if(a[j]&&a[j+3]){let b=a.slice();b[j]--;b[j+3]--;put(r,key(b),v*BigInt([1,3,6][j]*a[j]*a[j+3]))}}return r}
if(lapComplex(P).size)throw Error('harmonic');
// Independent real-Gaussian contraction of complex polynomial.
const cmul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],cz=[0n,0n],cu=new Map([[key(zero),[1n,0n]]]);function cput(m,k,v){let a=m.get(k)||cz,z=[a[0]+v[0],a[1]+v[1]];if(z[0]||z[1])m.set(k,z);else m.delete(k)}function cprod(a,b){let r=new Map;for(let[k,v]of a)for(let[l,w]of b)cput(r,key(vec(k).map((x,i)=>x+vec(l)[i])),cmul(v,w));return r}let cv=[];for(let i=0;i<3;i++){let a=zero.slice(),b=zero.slice();a[2*i]=1;b[2*i+1]=1;cv[i]=new Map([[key(a),[1n,0n]],[key(b),[0n,1n]]]);cv[i+3]=new Map([[key(a),[1n,0n]],[key(b),[0n,-1n]]])}
let rp=new Map;for(let[k,v]of P){let m=cu;for(let[i,e]of vec(k).entries())for(let j=0;j<e;j++)m=cprod(m,cv[i]);for(let[l,w]of m)cput(rp,l,[v*w[0],v*w[1]])}if([...rp.values()].some(x=>x[1]))throw Error('imaginary');let real=new Map([...rp].map(([k,v])=>[k,v[0]]));if([...real.keys()].some(k=>{let e=vec(k);return(e[1]+e[3]+e[5])%2}))throw Error('real reflection');
let lap=new Map;for(let[k,v]of real){let e=vec(k);for(let i=0;i<6;i++)if(e[i]>=2){let b=e.slice();b[i]-=2;put(lap,key(b),v*BigInt([1,1,3,3,6,6][i]*e[i]*(e[i]-1)))}}if(lap.size)throw Error('real harmonic');
let Rho=new Map;for(let i=0;i<6;i++)Rho=add(Rho,pow(vars[i],2),BigInt([144,144,48,48,24,24][i]));
let pairs=[],sum=new Map,sumSq=new Map;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){let v=centered[i].map((x,k)=>x-centered[j][k]),a=new Map,b=new Map;for(let k=0;k<3;k++){a=add(a,vars[2*k],BigInt(v[k]));b=add(b,vars[2*k+1],BigInt(v[k]))}let p=add(pow(a,2),pow(b,2));pairs.push(v);sum=add(sum,p);sumSq=add(sumSq,pow(p,2))}
if(add(sum,Rho,-2n).size)throw Error('pair norm sum');
let Dnum=add(scale(sumSq,4n),pow(Rho,2),-3n),P2=pow(real,2);
function gauss(p){let s=Q(0);for(let[k,c]of p){let a=vec(k);if(a.some(x=>x%2))continue;let num=c,deg=0;for(let i=0;i<6;i++){let j=a[i]/2;deg+=j;num*=df(a[i]-1)*BigInt([1,1,3,3,6,6][i])**BigInt(j)}s=A(s,Q(num,2n**BigInt(deg)))}return s}
let norm=gauss(P2),d1=gauss(mul(P2,Dnum)),d2=gauss(mul(P2,pow(Dnum,2))),rising=n=>{let p=1n;for(let i=0;i<n;i++)p*=BigInt(7+i);return p},mu=D(d1,M(norm,Q(4n*144n**2n*rising(2)))),D2=D(d2,M(norm,Q(16n*144n**4n*rising(4)))),variance=S(D2,M(mu,mu));if(cmp(mu,Q(17,56))||cmp(D2,Q(29,280)))throw Error('moments');
let beta2=M(Q(81,16),Q(25,7)),c=D(M(beta2,A(variance,D(M(mu,mu),Q(4)))),Q(28)),delta2=M(beta2,M(mu,mu)),a0=Q(12128417030075535n,10n**15n),poly=x=>S(M(Q(2),M(x,M(S(x,a0),S(x,a0)))),delta2);
// Digitwise decimal root search, not binary.
let f=x=>poly(Q(x,10n**15n))[0],tick=12n*10n**15n;for(let unit=10n**14n;unit>=1n;unit/=10n){while(f(tick+unit)<=0n){tick+=unit;if(tick>14n*10n**15n)throw Error('root')}if(unit===1n)break}
if(f(tick)>0n||f(tick+1n)<=0n)throw Error('root signs');let phys=M(Q(7,25),S(A(Q(1),Q(tick,10n**15n)),c)),floor=phys[0]*10n**15n/phys[1];
return{census,permutations:pr,complexP:[...P].map(([k,c])=>[vec(k),String(c)]),realTerms:real.size,realP:[...real].map(([k,c])=>[vec(k),String(c)]),pairVectorsScale12:pairs,norm:str(norm),rawD:str(d1),rawD2:str(d2),mu:str(mu),D2:str(D2),variance:str(variance),penalty:str(c),delta2:str(delta2),root:[String(tick),String(tick+1n)],rootSigns:[str(poly(Q(tick,10n**15n))),str(poly(Q(tick+1n,10n**15n)))],physical:str(phys),floor:String(floor)};})();
console.log(JSON.stringify(result,null,2));
