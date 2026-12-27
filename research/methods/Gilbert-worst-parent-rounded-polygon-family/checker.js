
const E=10000000n,s=3091191n,base=[[1521862,0],[1542652,233765],[1498821,457751],[1514374,702823],[1545595,974366],[1494596,1207138],[1500943,1500943]].map(a=>a.map(BigInt));
const assert=(x,m)=>{if(!x)throw Error(m)},abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){let r=a%b;a=b;b=r}return a};
const rat=(a,b=1n)=>{if(!b)throw Error("zero denom");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]};
const add=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>rat(a[0]*b[1]-b[0]*a[1],a[1]*b[1]),mul=(a,b)=>rat(a[0]*b[0],a[1]*b[1]),div=(a,b)=>rat(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1];
const neg=a=>[-a[0],a[1]],pointAdd=(a,b)=>[add(a[0],b[0]),add(a[1],b[1])],pointSub=(a,b)=>[sub(a[0],b[0]),sub(a[1],b[1])],cross=(a,b)=>sub(mul(a[0],b[1]),mul(a[1],b[0])),area=(o,a,b)=>cross(pointSub(a,o),pointSub(b,o));const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b);
function hull(P){P=P.slice().sort((a,b)=>Number(cmp(a[0],b[0])>0n)-Number(cmp(a[0],b[0])<0n)||Number(cmp(a[1],b[1])>0n)-Number(cmp(a[1],b[1])<0n));P=P.filter((p,i)=>!i||cmp(p[0],P[i-1][0])!==0n||cmp(p[1],P[i-1][1])!==0n);let A=[],B=[];for(let p of P){while(A.length>1&&area(A.at(-2),A.at(-1),p)[0]<=0n)A.pop();A.push(p)}for(let p of P.slice().reverse()){while(B.length>1&&area(B.at(-2),B.at(-1),p)[0]<=0n)B.pop();B.push(p)}return A.slice(0,-1).concat(B.slice(0,-1))}
function tile(){let P=[];for(let [u,v0] of base)for(let eps of [-1n,1n]){let v=eps*v0;let pts=[[2n*u,2n*v],[u-v,3n*u+v],[-u-v,3n*u-v],[-2n*u,-2n*v],[v-u,-3n*u-v],[u+v,-3n*u+v]];
 for(let [a,b] of pts){assert(abs(a)<=s&&abs(a)+abs(b)<=2n*s,"outside hex");P.push([rat(a,2n*E),rat(b,2n*E)])}}
 return hull(P)
}
function ellipse(){let P=[];for(let j=0n;j<=200n;j++){let d=30000n+j*j,u=rat(200n*j,d),v=rat(30000n-j*j,d);for(let a of [-1n,1n])for(let b of [-1n,1n]){let x=mul(u,rat(a)),y=mul(v,rat(b));assert(cmp(add(mul(rat(3n),mul(x,x)),mul(y,y)),rat(1n))===0n,"ellipse");P.push([x,y])}}return hull(P)}
function clip(P,a,b){let out=[];if(!P.length)return out;let prev=P.at(-1),f=area(a,b,prev);for(let q of P){let g=area(a,b,q),F=f[0]>=0n,G=g[0]>=0n;if(F!==G){let t=div(f,sub(f,g)),d=pointSub(q,prev);out.push(pointAdd(prev,[mul(d[0],t),mul(d[1],t)]));}if(G)out.push(q);prev=q;f=g}return out}
function areaLower(P){assert(P.length>=3,"empty");let k=0n,S=10n**18n;for(let i=0;i<P.length;i++){let v=cross(P[i],P[(i+1)%P.length]);k+=floor(v[0]*S,v[1])}assert(k>0n,"area");return k;} // twice axial area at scale1e18
function verify(){
 let K=tile(),C=ellipse(),neighbors=[[2n*s,0n],[s,3n*s],[-s,3n*s],[-2n*s,0n],[-s,-3n*s],[s,-3n*s]].map(a=>a.map(x=>rat(x,2n*E))),all=[],min=null;
 for(let j=0;j<neighbors.length;j++)for(let i=0;i<K.length;i++){// Translate K to neighbor and disk center to source p; clip in axial coordinates.
 let P=K.map(x=>pointSub(pointAdd(x,neighbors[j]),K[i]));for(let k=0;k<C.length;k++)P=clip(P,C[k],C[(k+1)%C.length]);
 let z=areaLower(P);if(min===null||z<min)min=z;all.push({neighbor:j,vertex:i,polygon:P.length,twiceAreaFloor:String(z)})
 }
 let sqrt=1732050807568877n,R=10n**15n;assert(sqrt*sqrt<3n*R*R,"sqrt3");
 let areaNum=min*sqrt,areaDen=2n*10n**18n*R;
 // λ=3.201, exact ln2 upper via atanh(1/3)=sum positive terms with geometric tail.
 let log=rat(0n);for(let k=0;k<30;k++)log=add(log,rat(2n,BigInt(2*k+1)*3n**BigInt(2*k+1)));let hi=add(log,rat(2n*9n,8n*61n*3n**61n));
 let lambda=rat(16n,5n),product=mul(lambda,rat(areaNum,areaDen));assert(cmp(product,hi)>0n,"no improvement");
 return {vertices:K.map(v=>v.map(r=>r.map(String))),ellipseVertices:C.length,checks:all,minTwiceAxialFloor:String(min),areaLower:[String(areaNum),String(areaDen)],lambda:lambda.map(String),ln2Upper:hi.map(String),positiveMargin:String(cmp(product,hi))}
}

console.log(JSON.stringify(verify(),null,2));
