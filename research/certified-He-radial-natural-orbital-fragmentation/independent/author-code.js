function solve(j){
const gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t}return a<0n?-a:a},R=(a,b=1n)=>{if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},A=(x,y)=>R(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),M=(x,y)=>R(x[0]*y[0],x[1]*y[1]),D=(x,y)=>R(x[0]*y[1],x[1]*y[0]),N=x=>[-x[0],x[1]],P=s=>R(...s.split('/').map(BigInt)),F=n=>{let a=1n;for(let i=2;i<=n;i++)a*=BigInt(i);return a},choose=(n,k)=>F(n)/F(k)/F(n-k),str=x=>x.join('/'),fl=x=>Number(x[0])/Number(x[1]);
const I=(i,j)=>{let z=R(0n);for(let k=0;k<=j;k++)z=A(z,R(F(i+k)*5n**BigInt(k),F(k)*10n**BigInt(i+k+1)));return M(R(F(j),5n**BigInt(j+1)),A(R(F(i),5n**BigInt(i+1)),N(z)))};
let L=Array.from({length:5},(_,n)=>Array.from({length:n+1},(_,k)=>R((-5n)**BigInt(k)*choose(n+2,n-k),F(k))));let h=L.map((_,n)=>R(F(n+2),125n*F(n)));let norm=P(j.norm),poly=j.raw[0].poly;
let C=L.map((l,i)=>L.map((m,k)=>{let v=R(0n);for(let d=0;d<poly.length;d++)for(let b=0;b<poly[d].length;b++){let q=P(poly[d][b]);if(!q[0])continue;for(let x=0;x<l.length;x++)for(let y=0;y<m.length;y++)v=A(v,M(M(M(q,l[x]),m[y]),A(I(d-b+x+2,b+y+2),I(d-b+y+2,b+x+2))))}return v}));
let rows=[];for(let k=1;k<5;k++)for(let i=0;i<k;i++){let a=C[i][i],b=C[i][k],c=C[k][k],det=D(A(M(a,c),N(M(b,b))),M(M(h[i],h[k]),norm));let frob=D(A(A(D(M(a,a),M(h[i],h[i])),D(M(c,c),M(h[k],h[k]))),D(M(R(2n),M(b,b)),M(h[i],h[k]))),norm);let s=D(M(det,det),frob);rows.push({i,k,det:str(det),frob:str(frob),s2:str(s),s2float:fl(s),trueLowerFloat:Math.max(0,Math.sqrt(fl(s))-.000670696303)**2})}
const T=10n**18n,isqrt=n=>{if(n<0n)throw Error("negative root");let a=0n,b=1n;while(b*b<=n)b*=2n;while(b-a>1n){let m=(a+b)/2n;if(m*m<=n)a=m;else b=m}return a},rootlo=x=>isqrt(x[0]*T*T/x[1]),rootup=x=>rootlo(x)+1n;
const eps=rootup(M(R(2n),A(R(1n),N(R(BigInt(j.cos),T)))));for(let row of rows){let s=rootlo(P(row.s2));row.trueLowerTick=((s>eps?s-eps:0n)**2n/T).toString();delete row.s2float;delete row.trueLowerFloat}
let lead=rootlo(D(M(C[0][0],C[0][0]),M(M(h[0],h[0]),norm)));let leading=(lead-eps)**2n/T;if(leading<=T/2n)throw Error("leading");
const loglo=x=>{if(x[0]<x[1])throw Error("log arg");let k=0n;while(x[0]>=2n*x[1]){x=D(x,R(2n));k++}const f=y=>{let Q=10n**40n,z=D(A(y,N(R(1n))),A(y,R(1n))),p=z[0]*Q/z[1],z2=p*p/Q,sum=0n;for(let i=0;i<80;i++){sum+=p/BigInt(2*i+1);p=p*z2/Q}return R(2n*sum,Q)};return A(f(x),M(R(k),f(R(2n))))};
let best=rows.reduce((a,b)=>BigInt(a.trueLowerTick)>BigInt(b.trueLowerTick)?a:b),a=R(BigInt(j.sharp[1].lo),T),b=R(BigInt(best.trueLowerTick),T),c=A(R(1n),N(A(a,b)));let entropy=A(A(M(a,loglo(D(R(3n),a))),M(b,loglo(D(R(1n),b)))),M(c,A(R(1n),N(c))));let ticks=entropy[0]*T/entropy[1];
return {h:h.map(str),C:C.map(r=>r.map(str)),rows,eps:eps.toString(),leading:leading.toString(),best:[best.i,best.k],nonLeadingAngularPlusRadialTick:((a[0]*T/a[1])+(b[0]*T/b[1])).toString(),entropyTick:ticks.toString(),controls:{rankOneRadialSecond:0,angularOnlyTick:j.entropyLower}}}


// Node: node verify.js angular-rows.json
if(typeof require!=='undefined'){const j=JSON.parse(require('fs').readFileSync(process.argv[2],'utf8')); console.log(JSON.stringify(solve(j),null,2))}
