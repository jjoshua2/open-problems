function verify(){
const q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("0");if(b<0n){a=-a;b=-b}let x=a<0n?-a:a,y=b;while(y){let z=x%y;x=y;y=z}return[a/x,b/x]},add=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>q(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>n<0?pow(div(q(1),a),-n):q(a[0]**BigInt(n),a[1]**BigInt(n)),fac=n=>{if(n<0)throw Error("power");let v=1n;for(let j=2;j<=n;j++)v*=BigInt(j);return v},zero=q(0),sum=a=>a.reduce(add,zero),bin=(a,b)=>fac(a)/fac(b)/fac(a-b),moment=(p,a)=>div(q(fac(p)),pow(a,p+1)),pc=(a,b)=>{let c=Array.from({length:a.length+b.length-1},()=>zero);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=add(c[i+j],mul(a[i],b[j]));return c};
const R={1:{n:1,l:0,a:q(2),p:[q(1)]},20:{n:2,l:0,a:q(1),p:[q(1),q(-1)]},21:{n:2,l:1,a:q(1),p:[zero,q(1)]},30:{n:3,l:0,a:q(2,3),p:[q(3),q(-4),q(8,9)]},31:{n:3,l:1,a:q(2,3),p:[zero,q(4),q(-4,3)]},32:{n:3,l:2,a:q(2,3),p:[zero,zero,q(1)]}};
function radial(a,b){return {a:add(a.a,b.a),p:pc(a.p,b.p)}}
function norm(a,b){let x=radial(a,b);return sum(x.p.map((v,j)=>mul(v,moment(j+2,x.a))))}
function order(a,b,p,t){if(p<0||t<0)throw Error("negative"); // r>=s: integrate r=s+u using binomial
return sum(Array.from({length:p+1},(_,j)=>mul(q(bin(p,j)),mul(moment(p-j,a),moment(t+j,add(a,b))))))}
function kernel(l,m){if(m===2){if(l===0)return [[2,0,q(1)],[0,2,q(1)]];if(l===1)return[[1,1,q(-2,3)]];return []}
if(l===0)return [[1,0,q(1)],[-1,2,q(1,3)]];
return [[1-l,l,q(-1,(2*l-1)*(2*l+1))],[-1-l,l+2,q(1,(2*l+1)*(2*l+3))]]}
function oneHalf(a,b,l,m){let z=zero;for(let i=0;i<a.p.length;i++)for(let j=0;j<b.p.length;j++){if(!a.p[i][0]||!b.p[j][0])continue;for(let [u,v,c] of kernel(l,m))z=add(z,mul(mul(mul(a.p[i],b.p[j]),c),order(a.a,b.a,i+2+u,j+2+v)))}return z}
function both(a,b,l,m){return add(oneHalf(a,b,l,m),oneHalf(b,a,l,m))}
for(let l=0;l<=2;l++){let a=Object.values(R).filter(x=>x.l===l);for(let i=0;i<a.length;i++)for(let j=0;j<i;j++)if(norm(a[i],a[j])[0])throw Error("nonorthogonal radial");} let res=[];const str=x=>x.map(String).join("/");for(let n of [2,3])for(let l of [0,1,2])for(let sg of [1,-1])for(let m of [1,2]){let orb=Object.values(R).filter(x=>x.n>1&&x.n<=n&&x.l===l);if(!orb.length)continue;
let ss=orb.map(x=>mul(norm(R[1],R[1]),norm(x,x)));let J=orb.map(x=>orb.map(y=>add(both(radial(R[1],R[1]),radial(x,y),0,m),mul(q(sg),both(radial(R[1],y),radial(x,R[1]),l,m)))));
let tail=sub(q(-2),q(2,(n+1)**2)),bare=orb.map(x=>sub(q(-2),q(2,x.n**2)));
function test(t){if(sub(t,tail)[0]>0n)return false;let d=bare.map(b=>sub(t,b));if(d.some(x=>x[0]<=0n))throw Error("threshold below active bare");let A=J.map((row,i)=>row.map((v,j)=>sub(i===j?div(ss[i],pow(d[i],m)):zero,v)));return A[0][0][0]>0n&&(A.length===1||sub(mul(A[0][0],A[1][1]),mul(A[0][1],A[1][0]))[0]>0n)}
// if threshold below any active bare, use positive reserve target zero for such rows by dropping their named products; binary bounds target between max bare and tail for n3. 
const floor=(a,s)=>{let z=a[0]*s;return z/a[1]-(z<0n&&z%a[1]?1n:0n)},den=10n**12n;let lo=-floor(neg(bare.at(-1)),den)+1n, hi=floor(tail,den);let passed=test(q(lo,10n**12n));
if(passed)while(hi-lo>1n){let k=(hi+lo)/2n;if(test(q(k,10n**12n)))lo=k;else hi=k}if(passed&&test(q(hi,10n**12n)))lo=hi;
res.push({n,l,sg,m,ss:ss.map(str),J:J.map(r=>r.map(str)),lo:passed?String(lo):null,tail:str(tail),next:passed?test(q(lo+1n,10n**12n)):null})}
return res}
console.log(JSON.stringify(verify(),null,2));
