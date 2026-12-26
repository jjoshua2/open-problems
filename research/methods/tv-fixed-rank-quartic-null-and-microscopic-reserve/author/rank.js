function ranktest(d,P=1009){
const nx=8,N=64,mod=x=>(x%8+8)%8;
function canonical(A){let best=Infinity;for(let i of A){let B=A.map(j=>mod(j%8-i%8)+8*mod(Math.floor(j/8)-Math.floor(i/8))).sort((a,b)=>a-b);let k=B.reduce((s,x)=>64*s+x,0);if(k<best)best=k}return best}
function each(k,fn){let A=[];function go(i){if(A.length===k)return fn(A)===false?false:true;for(let j=i;j<=N-(k-A.length);j++){A.push(j);if(go(j+1)===false)return false;A.pop()}return true}go(0)}
let names=new Map;each(d-1,A=>{let k=canonical(A);if(!names.has(k))names.set(k,names.size)});let M=names.size,fit=Array.from({length:256},(_,x)=>{for(let a=0;a<8;a++){let y=0;for(let j=0;j<4;j++)y|=1<<mod(a+j);if((x&~y)===0)return true}return false});
function local(A){let x=0,y=0;for(let i of A){x|=1<<(i%8);y|=1<<(i>>3)}return fit[x]&&fit[y]}
let piv=Array(M),witnesses=[],examined=0,nonlocal=0,unique=new Set;
let inv=a=>{let r=1,b=a,k=P-2;while(k){if(k&1)r=r*b%P;b=b*b%P;k>>=1}return r};
each(d,A=>{examined++;if(local(A))return;nonlocal++;let k=canonical(A);if(unique.has(k))return;unique.add(k);
let v=new Int32Array(M);for(let i=0;i<d;i++){let B=A.filter((_,j)=>i!==j);v[names.get(canonical(B))]++}
for(let j=0;j<M;j++)if(v[j]){if(!piv[j]){let f=inv(v[j]);for(let k=j;k<M;k++)v[k]=v[k]*f%P;piv[j]=v;witnesses.push({subset:A.slice(),pivot:j});break;}else{let f=v[j];for(let k=j;k<M;k++)v[k]=((v[k]-f*piv[j][k])%P+P)%P}}
if(witnesses.length===M)return false;});
return {d,P,M,rank:witnesses.length,examined,nonlocal,unique:unique.size,witnesses,names:[...names.keys()]};
}