function certify(){
const R=10n**60n,T=10n**15n,F=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),C=(a,b)=>-F(-a,b),ck=(a,m)=>{if(!a)throw Error(m)};
function atan(d,n){let l=0n,u=0n;for(let i=0;i<n;i++){let t=i%2?-R:R,b=BigInt(2*i+1)*d**BigInt(2*i+1);l+=F(t,b);u+=C(t,b)}let e=C(R,BigInt(2*n+1)*d**BigInt(2*n+1));return n%2?[l-e,u]:[l,u+e]}
function root(x){let l=0n,h=8n*R;while(h-l>1n){let m=(l+h)>>1n;if(m*m<=x)l=m;else h=m}return l}
let a=atan(5n,60),b=atan(239n,30),pi=[16n*a[0]-4n*b[1],16n*a[1]-4n*b[0]],norm=[3n*R+root(2n*pi[0]*R),3n*R+root(2n*pi[1]*R)+1n];
let p1=F(T*R,12n*norm[1]),p2=F(T*R,960n*norm[1]),A=2n*p1,B=2n*p2,C0=T-A-B;
function logRange(a,b){ck(a>=b&&a<=2n*b,'range');let x=a-b,y=a+b,l=0n,u=0n,n=80;for(let k=0;k<n;k++){let j=BigInt(2*k+1),z=2n*R*x**j,d=j*y**j;l+=F(z,d);u+=C(z,d)}let j=BigInt(2*n+1);return [l,u+C(2n*R*x**j*y*y,j*y**j*(y*y-x*x))]}
let ln2=logRange(2n,1n);
function log(a,b){ck(a>0n&&a<=b,'prob');let k=0n;while(a<b){a*=2n;k++}let v=logRange(a,b);return [v[0]-k*ln2[1],v[1]-k*ln2[0]]}
function H([a,b,c]){let l=0n,u=0n;for(let x of [a,b,c]){if(!x)continue;let q=log(x,T);l+=F(-x*q[1],T);u+=C(-x*q[0],T)}return [F(l*T,ln2[1])+a+b,C(u*T,ln2[0])+a+b]}
let vertices=[[A,B,C0],[T-B,B,0n],[A,T-A,0n]],entropy=vertices.map(H),lower=entropy.map(x=>x[0]).reduce((a,b)=>a<b?a:b);ck(lower>150000000000000n&&lower>77170126762903n,'gates');
return JSON.parse(JSON.stringify({scale:T,pi,norm,p1,p2,vertices,entropy,lower,prior:77170126762903n,gainLower:lower-77170126762903n,freeAngularEntropy:0,gate:true},(_,v)=>typeof v==='bigint'?String(v):v))
}
if(typeof module!=='undefined'&&require.main===module)console.log(JSON.stringify(certify(),null,2))
