function phScan(lines){let g=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a},R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let z=g(a,b);return[a/z,b/z]},P=s=>s.includes('/')?R(...s.split('/')):s.includes('.')?R(BigInt(s.replace('.','')),10n**BigInt(s.split('.')[1].length)):R(s),add=(a,b)=>R(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],ss=a=>a.map(String).join('/'),rows=[];
for(let l of lines){let [id,L]=l.split(','),m=id.match(/^(Hubbard\/(?:square|rectangular-\d+x\d+|chain)_(\d+)_([AOP]+))_(\d+)_(-?\d+(?:\.\d+)?)(?:_t12_(-?\d+(?:\.\d+)?))?$/);if(!m)continue;rows.push({id,key:m[1],N:BigInt(m[2]),b:m[3],m:BigInt(m[4]),U:P(m[5]),t:P(m[6]||'0'),L:P(L),line:l})}
let out=[];for(let x of rows){let best=x.L,w=null;for(let y of rows){if(x.id===y.id||x.key!==y.key)continue;let L=null,method=null;
if(x.m+y.m===x.N&&cmp(x.U,y.U)===0n&&x.t[0]*y.t[1]+y.t[0]*x.t[1]===0n){ // full PH donor y -> x
L=add(y.L,mul(y.U,R(y.N-2n*y.m,y.N)));method='both PH'}
if(x.m*2n===x.N&&y.m===x.m&&!x.t[0]&&!y.t[0]&&x.U[0]*y.U[1]+y.U[0]*x.U[1]===0n){L=add(y.L,mul(x.U,R(1n,2n)));method='down PH'}
if(L&&cmp(L,best)>0n){best=L;w={donor:y.id,donorL:ss(y.L),method}}}if(w){let gain=sub(best,x.L);out.push({id:x.id,prior:ss(x.L),new:ss(best),gain:ss(gain),gainApprox:Number(gain[0])/Number(gain[1]),...w})}}
return{total:rows.length,wins:out.sort((a,b)=>b.gainApprox-a.gainApprox)}}
