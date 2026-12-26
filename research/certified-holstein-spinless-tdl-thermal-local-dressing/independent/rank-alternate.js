function independentControls(){
const F=n=>{let f=1n;for(let k=2;k<=n;k++)f*=BigInt(k);return f},rows=[];let count=0;
for(let w of [2n,3n,7n])for(let m=1;m<=8;m++){let P=Array(2*m+1).fill(0n);for(let a=0;a<=m;a++)for(let b=0;b<=m-a;b++){let c=m-a-b;P[b+2*c]+=F(m)/(F(a)*F(b)*F(c))*w**BigInt(b)}let center=P[m],sum=P.reduce((a,b)=>a+b,0n);if(sum!==(w+2n)**BigInt(m)||center*BigInt(2*m+1)<sum||P.some((x,i)=>x!==P[2*m-i]||x>center))throw Error("center");if(w===2n&&m>1&&center<=2n**BigInt(m))throw Error("fixed rank");rows.push([String(w),m,String(center),String(sum)]);count+=P.length}
// real antisymmetric J/i columns, CAR parity in orbital order 0,1,2.
let A=Array.from({length:8},()=>Array(8).fill(0));const pc=x=>{let d=0;while(x){x&=x-1;d++}return d},sign=(x,i)=>pc(x&((1<<i)-1))%2?-1:1;
for(let x=0;x<8;x++)for(let j of [1,2])for(let [a,b,w] of [[0,j,1],[j,0,-1]])if((x&(1<<b))&&!(x&(1<<a))){let y=x^(1<<b),z=y^(1<<a);A[z][x]+=w*sign(x,b)*sign(y,a)}
const C=A.map((r,i)=>r.map((_,j)=>-r.reduce((s,v,k)=>s+v*A[k][j],0)));if(A.some((r,i)=>r.some((v,j)=>v!==-A[j][i])))throw Error("antisym");
const C2=C.map((r,i)=>r.map((_,j)=>r.reduce((s,v,k)=>s+v*C[k][j],0)));if(C2.some((r,i)=>r.some((v,j)=>v!==2*C[i][j])))throw Error("J² spectrum");
const trace=C.reduce((s,r,i)=>s+r[i],0);if(trace!==8)throw Error("trace");
return{count,rows,J2:C,J2trace:trace,J2poly:"C²=2C"}}
