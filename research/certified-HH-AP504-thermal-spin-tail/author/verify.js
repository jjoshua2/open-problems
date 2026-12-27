// node verify.js inherited-AP-rows.json
const assert=(x)=>{if(!x)throw Error("failed")}, S=10n**12n;
const C=(n,k)=>{if(k<0||k>n)return 0n;let x=1n;for(let j=1;j<=Math.min(k,n-k);j++)x=x*BigInt(n-j+1)/BigInt(j);return x};
const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b);
function f(n,d){return [BigInt(n),BigInt(d)]} const add=(a,b)=>[a[0]*b[1]+b[0]*a[1],a[1]*b[1]],mul=(a,b)=>[a[0]*b[0],a[1]*b[1]],pow=(a,k)=>[a[0]**BigInt(k),a[1]**BigInt(k)],lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
// 333/106<pi<355/113, alternating sin Taylor. sin increasing on [0,pi/2].
function kinetic(p){let x=f(355*p,113*504),y=f(333,106*504),up=add(add(x,mul(f(-1,6),pow(x,3))),mul(f(1,120),pow(x,5))),dn=add(y,mul(f(-1,6),pow(y,3)));return ceil(4n*up[0]*dn[1],up[1]*dn[0])}
function run(input){let result=[]; let fac=1n, e=f(1,1); for(let j=1;j<=10;j++){fac*=BigInt(j);e=add(e,[1n,fac])};assert(lt(f(271828,100000),e));assert(271828n**5n>100n*100000n**5n);
for(let e of input.filter(x=>x.N==504)){let G=e.g=="4"?400000000000n:BigInt(e.g),cd=5n*10n**22n,cn=G*G,un=2n*cn-cd,U=BigInt(e.U);
assert(e.rows.length===253&&e.rows.every((x,i)=>x.m===i&&(!i||(BigInt(x.L)>=BigInt(e.rows[i-1].L)&&BigInt(x.old)>=BigInt(e.rows[i-1].old)))));let cold=[];function check(m,b,key){let p=252-m,L=BigInt(e.rows[m][key]),A=floor(-S*(504n*cn+BigInt(p)*(un+4n*cd)),cd),X=BigInt(b-1)*L+A-BigInt(b)*U;
if(L<=U||X<0n)return {pass:false,X:String(X),m};let k=X/S;if(k>2000n)k=2000n; // e^X ≥ (271828/100000)^floor X; strict downward from Taylor e^1
let den=271828n**k*99n**503n,num=C(504,p)**2n*100n**503n*100000n**k;let pass=den>=10n*num;return {pass,X:String(X),m,k:String(k),capScaled:String(ceil(S*num,den)>S?S:ceil(S*num,den))}}
for(let b of [2,4,5,10,20,50,100])for(let key of ["old","L"]){let lo=0,hi=252;assert(check(hi,b,key).pass);while(lo+1<hi){let t=(lo+hi)>>1;if(check(t,b,key).pass)hi=t;else lo=t}cold.push({b,key,selected:check(hi,b,key),predecessor:check(hi-1,b,key)})}
let hot=[];for(let m of (e.g=="4"?[119,120,126]:[126,148,149,150])){let p=252-m,K=kinetic(p),r=Number(ceil(K*cd,un)),num0=C(504,p),den0=C(504,252);let maxN=0n,maxD=1n,worst=-1,fail=0;
for(let d=0;d<=p;d++){let a=num0*C(504-p,d)*C(p,p-d),b=den0*C(252,d+r)**2n; if(b==0n){fail++;continue} if(10n*a>b)fail++;if(a*maxD>maxN*b){maxN=a;maxD=b;worst=d}}
let cap=ceil(S*maxN,maxD);hot.push({m,p,K:String(K),r,rows:p+1,fail,worst,capIfAllPass:fail?null:String(cap),maxSupportedRatioScaled:String(cap)})}
result.push({g:e.g,U:e.U,cold,hot})}return result}
if(typeof process!=="undefined"&&process.argv&&process.argv[2])console.log(JSON.stringify(run(JSON.parse(require("fs").readFileSync(process.argv[2],"utf8"))),null,2));