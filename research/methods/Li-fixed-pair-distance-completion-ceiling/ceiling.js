function audit(a){
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};
const f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error('zero');let d=gcd(a,b);return[a/d,b/d]},parse=s=>f(...s.split('/')),add=(a,b)=>f(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>f(a[0]*b[0],a[1]*b[1]),div=(a,b)=>f(a[0]*b[1],a[1]*b[0]),Z=f(0),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],cmp=(a,b)=>a[0]*b[1]-a[1]*b[0],str=x=>x.join('/');
function solve(cap){let idx=[0],seen=new Set(idx);for(let u=0;u<idx.length;u++){let i=idx[u];for(let j=0;j<cap;j++)if(parse(a.D[i][j])[0]!==0n&&!seen.has(j)){idx.push(j);seen.add(j)}}idx.sort((a,b)=>a-b);let n=idx.length,M=idx.map(i=>idx.map(j=>parse(a.D[i][j]))),b=idx.map(i=>i===0?parse(a.G[0]):Z);for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(!eq(M[i][j],M[j][i]))throw Error('nonsymmetric');let piv=[];for(let i=0;i<n;i++){let p=M[i][i];if(p[0]<=0n)throw Error('nonpositive');piv.push(str(p));for(let j=i+1;j<n;j++){if(M[j][i][0]===0n)continue;let c=div(M[j][i],p);M[j][i]=Z;for(let k=i+1;k<n;k++)M[j][k]=sub(M[j][k],mul(c,M[i][k]));b[j]=sub(b[j],mul(c,b[i]))}}
let q=Array.from({length:n},()=>Z);for(let i=n-1;i>=0;i--){let u=b[i];for(let j=i+1;j<n;j++)u=sub(u,mul(M[i][j],q[j]));q[i]=div(u,M[i][i])}
// exact full reproduction, including every zero cross row not in connected component.
let map=new Map(idx.map((i,j)=>[i,q[j]]));for(let i=0;i<cap;i++){let v=Z;for(let j of idx)v=add(v,mul(parse(a.D[i][j]),map.get(j)));if(!eq(v,i===0?parse(a.G[0]):Z))throw Error('full residual '+i)}
let d=q[0],boundary=add(f(-459,50),mul(f(3),d)),limit=add(f(-9),mul(f(3),d)),target=f(-7492682587325n,1000000000000n);let need=div(add(target,f(9)),f(3));let actualNeed=div(add(target,f(459,50)),f(3));if(cmp(boundary,target)>=0||cmp(limit,target)>=0)throw Error('no obstruction');return{cap,component:n,idx,q:q.map(str),piv,diagonal:str(d),n5OrExteriorBoundary:str(boundary),diffuseLimit:str(limit),target:str(target),requiredLimitReserve:str(need),requiredN5Reserve:str(actualNeed),limitShortfall:str(sub(need,d)),actualShortfall:str(sub(actualNeed,d))}
}
return [solve(196),solve(228)]
}
const fs=require('fs');const a=JSON.parse(fs.readFileSync(process.argv[2],'utf8'));if(a.n!==30||a.pairs.length!==228||a.G[0]!=='1/16'||a.pairs[0][0]!==0||a.pairs[0][1]!==0)throw Error('pair geometry');
for(let i=0;i<196;i++){if(a.pairs[i][0]!==Math.floor(i/14)||a.pairs[i][1]!==i%14)throw Error('n3 cover')}
for(let i=196;i<228;i++){let [k,l]=a.pairs[i];if(!(k===0&&l>=14&&l<30||l===0&&k>=14&&k<30))throw Error('n4 support')}
if(new Set(a.pairs.map(x=>x.join())).size!==228)throw Error('duplicate');
const output=audit(a);console.log(JSON.stringify(output,null,2));
