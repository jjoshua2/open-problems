function alternateRadial(author){
const M=1024n,S=1000000n,choose=(n,k)=>{if(k<0||k>n)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n+1-i)/BigInt(i);return z},floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b),mul=(a,b)=>{let o=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)o[i+j]+=a[i]*b[j];return o};
let h=mul([1n,-4n,6n,-4n,1n],[5n,8n,2n]),P=Array(5).fill(0n);
const c=[10000n,15325n,12634n,30320n,40000n];
for(let j=0;j<=4;j++)for(let k=0;k<=4-j;k++)P[j+k]+=c[j]*choose(4,j)*choose(4-j,k)*(-1n)**BigInt(k);
const W=mul(h,P),D=W.slice(1).map((v,i)=>20000n*(h[i+1]??0n)-BigInt(i+3)*v);
let result={},report=[];
for(const [name,A,den] of [['W',W,50000n],['D',D,400000n],['h',h,5n]]){
const n=A.length-1,f=Array.from({length:n},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n),denom=den*M**BigInt(n)*f;
let equal=0,tighter=0,table=[];
for(let m=0n;m<M;m++){
let v=Array(n+1).fill(0n);
for(let j=0;j<=n;j++)for(let k=j;k<=n;k++)v[j]+=A[k]*choose(k,j)*m**BigInt(k-j)*M**BigInt(n-k);
const B=v.map((_,k)=>v.slice(0,k+1).reduce((s,x,j)=>s+x*choose(k,j)*(f/choose(n,j)),0n));
let lo=B.reduce((a,b)=>a<b?a:b),hi=B.reduce((a,b)=>a>b?a:b);
let l=Number(floor(lo*S,denom)),u=Number(ceil(hi*S,denom)),orig=author[name][Number(m)];
if(orig[0]>l||orig[1]<u)throw Error('direct Bernstein '+name+' '+m);
if(orig[0]===l&&orig[1]===u)equal++;else tighter++;
table.push([l,u]);
}
result[name]=table;report.push({name,degree:n,binCount:table.length,equal,tighter,coefficients:A.map(String),denominator:String(den)});
}
return {report,result};
}