function moments(){
const O=[[0,0],[1,0],[0,1],[2,0],[1,1],[0,2]],norm=[1,1,1,2,1,2],fac=n=>{let a=1n;for(let i=2;i<=n;i++)a*=BigInt(i);return a},bin=(n,k)=>fac(n)/fac(k)/fac(n-k),mom=p=>p%2?0n:(p===0?1n:BigInt(p-1)*mom(p-2)),H=[[1],[0,1],[-1,0,1]],M=Array.from({length:3},(_,a)=>Array.from({length:3},(_,b)=>Array.from({length:13},(_,p)=>H[a].reduce((sum,c,i)=>sum+H[b].reduce((s,d,j)=>s+BigInt(c*d)*mom(p+i+j),0n),0n))));
const perms=n=>{let a=[];function r(p,s){if(p.length===n){a.push([p,s]);return}for(let j=0;j<n;j++)if(!p.includes(j))r([...p,j],s*((p.filter(i=>i>j).length%2)?-1:1))}r([],1);return a};
const out={};for(let type=0;type<3;type++){let n=type+2, pp=perms(n), inj=[];function r(p){if(p.length===n){inj.push(p);return}for(let j=0;j<6;j++)if(!p.includes(j))r([...p,j])}r([]);
const cache=new Map(),axis=(ab,p,q)=>{let key=ab.join('')+':'+p+','+q;if(cache.has(key))return cache.get(key);let z=0n;for(let i=0;i<=2*p;i++)for(let j=0;j<=2*q;j++){let ex=[i,2*p-i,0,0];if(type===0){ex[0]+=j;ex[1]+=2*q-j}else if(type===1){ex[0]+=j;ex[2]+=2*q-j}else{ex[2]+=j;ex[3]+=2*q-j}let t=bin(2*p,i)*bin(2*q,j)*((i+j)%2?-1n:1n);for(let k=0;k<n;k++){let x=ab[k];t*=M[Math.floor(x/3)][x%3][ex[k]]}z+=t}cache.set(key,z);return z};
for(const [a,b] of [[2,0],[3,0],[2,2],[2,3],[3,3]]){if(type>0&&b===0)continue;let sum=0n;for(const l of inj){let den=l.reduce((s,v)=>s*norm[v],1);for(const [p,sg] of pp){let rr=p.map(i=>l[i]),ax=l.map((x,i)=>3*O[x][0]+O[rr[i]][0]),ay=l.map((x,i)=>3*O[x][1]+O[rr[i]][1]);let z=0n;for(let i=0;i<=a;i++)for(let j=0;j<=b;j++)z+=bin(a,i)*bin(b,j)*axis(ax,i,j)*axis(ay,a-i,b-j);sum+=BigInt(sg*4/den)*z}}// normalized marginal divide 4 * falling factorial
let d=4n;for(let j=0;j<n;j++)d*=BigInt(6-j);out[type+':'+a+','+b]=[String(sum),String(d)]}
}return out;}
function certify(r){
const abs=x=>x<0n?-x:x,gcd=(a,b)=>b?gcd(b,a%b):abs(a),F=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);let g=gcd(n,d);return [n/g,d/g]},add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),sub=(a,b)=>add(a,[-b[0],b[1]]),pow=(a,k)=>F(a[0]**BigInt(k),a[1]**BigInt(k)),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],floor=a=>a[0]/a[1],P=10n**30n;
function isqrt(n){if(n<0n)throw Error('negative');if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
function rt(a,up=false){let x=isqrt(floor(mul(a,F(P*P))));return F(x+(up?1n:0n),P)}
let m=(type,a,b)=>F(...r[type+':'+a+','+b]),D=k=>{let z=2n**BigInt(k);for(let i=0;i<k;i++)z*=BigInt(26+2*i);return F(z)},s=div(mul(F(15),m(0,2,0)),D(2)),t=div(mul(F(15),m(0,3,0)),D(3)),pair=(a,b)=>div(add(add(mul(F(15),m(0,a,b)),mul(F(120),m(1,a,b))),mul(F(90),m(2,a,b))),D(a+b)),ss=pair(2,2),st=pair(2,3),tt=pair(3,3);
let A=F(53,5),B=F(-4),C=F(-663,100),mu=add(add(mul(A,s),mul(B,t)),C),g2=add(add(add(mul(pow(A,2),ss),mul(pow(B,2),tt)),pow(C,2)),mul(F(2),add(add(mul(mul(A,B),st),mul(mul(A,C),s)),mul(mul(B,C),t)))),beta=div(g2,mu);
let c0=mul(F(15),rt(F(5))),c1=add(c0,F(3,4));
// tangent exact on fixed rational a, lower c0 as actual potential comparison
function base(m,c,a){let z=sub(F(1,4),div(c,mul(F(2),pow(a,3))));return add(F(1),add(mul(F(2*(m+1)),rt(z)),div(mul(F(3,2),c),a)))}
let e0=base(12,c0,F(5717,1000)),e1=base(12,c1,F(5717,1000)),e2=base(13,c1,F(5869,1000));
let tick=10n**15n;
function gap(E){let rho=rt(mul(F(2),sub(E,F(1))),true);return div(mul(F(52),mu),mul(rho,add(F(52),mul(beta,rho))))}
function pass(n){let e=F(n,tick);return !lt(add(e1,gap(e)),e)}
let lo=20n*tick,hi=21n*tick;while(hi-lo>1n){let x=(hi+lo)/2n;if(pass(x))lo=x;else hi=x}if(!pass(lo)||pass(hi))throw Error('root');
const str=a=>a.map(String),tickdown=a=>String(floor(mul(a,F(tick))));
return {s:str(s),t:str(t),ss:str(ss),st:str(st),tt:str(tt),mu:str(mu),g2:str(g2),beta:str(beta),var:str(sub(g2,pow(mu,2))),c0:str(c0),c1:str(c1),oldMatched:tickdown(e0),defectOnly:tickdown(e1),otherK:tickdown(e2),root:String(lo),next:String(hi),rootPass:pass(lo),nextPass:pass(hi),gain:String(lo-20015168114431000n),margin:String(lo-20505417453253000n)}
}

const rows=moments(); console.log(JSON.stringify({rows,cert:certify(rows)},null,2));
