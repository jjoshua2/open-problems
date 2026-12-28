
function basisL0Even(degree=2){
const base=32,w=[1,32,1024,32768,1048576,33554432],p=(...a)=>new Map(a),add=(A,B,k=1n)=>{let z=new Map(A);for(let [j,n]of B){let v=(z.get(j)||0n)+k*n;if(v)z.set(j,v);else z.delete(j)}return z},mul=(A,B)=>{let z=new Map;for(let[a,x]of A)for(let[b,y]of B){let k=a+b;z.set(k,(z.get(k)||0n)+x*y)}for(let[k,v]of z)if(!v)z.delete(k);return z},scale=(A,s)=>new Map([...A].map(([k,v])=>[k,v*s])),pow=(A,n)=>{let z=p([0,1n]);for(let i=0;i<n;i++)z=mul(z,A);return z},ex=k=>{let a=[];for(let i=0;i<6;i++){a.push(k%32);k=Math.floor(k/32)}return a},conj=A=>new Map([...A].map(([k,v])=>{let a=ex(k);return [a[0]*w[3]+a[1]*w[4]+a[2]*w[5]+a[3]*w[0]+a[4]*w[1]+a[5]*w[2],v]}));
const trans=[[2,0,0,2,1],[-2,0,0,2,-1],[1,1,3,-1,-1],[-1,-1,3,-1,1],[-1,1,-3,-1,1],[1,-1,-3,-1,-1]];
// x=X,y=2Y: P23 x'=(x+y)/2, y'=(3x-y)/2; P12 -x,y. group permutations above all S3 determinant signs.
function subst(k,t){let e=ex(k),v=[];for(let i of [0,3])v.push(p(...[[w[i],BigInt(t[0])],[w[i+1],BigInt(t[1])]].filter(x=>x[1])),p(...[[w[i],BigInt(t[2])],[w[i+1],BigInt(t[3])]].filter(x=>x[1])),p([w[i+2],2n]));let out=p([0,1n]);for(let i=0;i<6;i++)out=mul(out,pow(v[i],e[i]));return out}
let keys=[],h=[],a=[];function mon(start,n,k,arr){if(!n){arr.push(k);return}for(let i=start;i<(start<3?3:6);i++)mon(i,n-1,k+w[i],arr)}mon(0,degree,0,h);mon(3,degree,0,a);for(let x of h)for(let y of a)keys.push(x+y);let P=[],echelon=[],gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};
function primitive(a){if(!a.size)return a;let g=[...a.values()].reduce(gcd),k=Math.min(...a.keys());if(a.get(k)<0n)g=-g;return new Map([...a].map(([k,v])=>[k,v/g]))}
for(let k of keys){let v=p();for(let t of trans)v=add(v,subst(k,t),BigInt(t[4]));v=primitive(add(v,conj(v)));let z=v;for(let e of echelon){let i=Math.min(...e.keys());if(z.has(i))z=primitive(add(scale(z,e.get(i)),e,-z.get(i)))}if(z.size){P.push(v);echelon.push(z)}}
function lap(A){let l=p();for(let [k,v]of A){let e=ex(k);for(let i=0;i<3;i++)if(e[i]&&e[i+3])l=add(l,p([k-w[i]-w[i+3],v*BigInt([1,3,6][i]*e[i]*e[i+3])]))}return l}
if(P.some(v=>lap(v).size))throw Error("nonharmonic");for(let v of P){if(add(v,conj(v),-1n).size)throw Error('reflection parity');for(let t of trans){let q=new Map;for(let [k,c] of v)q=add(q,subst(k,t),c);if(add(q,v,-BigInt(t[4])*2n**BigInt(2*degree)).size)throw Error('S3 sign')}}
return {P,w,ex,p,add,mul,scale,pow,conj,trans,subst}
}

function computeN4Even(){
let {P,w,ex,p,add,mul,scale,pow,conj,trans,subst}=basisL0Even(),v=P[0];if(P.length!==1)throw Error("rank");
let x=p([w[0],1n]),y=p([w[1],1n]),z=p([w[2],1n]),X=conj(x),Y=conj(y),Z=conj(z),Rho=add(add(scale(mul(x,X),36n),scale(mul(y,Y),12n)),scale(mul(z,Z),6n)),pairs=[[6,0,0],[3,3,0],[-3,3,0],[3,1,2],[-3,1,2],[0,-2,2]].map(a=>{let c=p(...a.flatMap((v,i)=>v?[[w[i],BigInt(v)]]:[]));return mul(c,conj(c))}),D=scale(pow(Rho,2),-3n);for(let q of pairs)D=add(D,pow(q,2),4n);let fac=[1n];for(let i=1;i<=30;i++)fac.push(fac.at(-1)*BigInt(i));let gm=k=>{let a=ex(k);if(a.slice(0,3).some((v,i)=>v!==a[i+3]))return 0n;return fac[a[0]]*fac[a[1]]*fac[a[2]]*3n**BigInt(a[1])*6n**BigInt(a[2])},normPoly=mul(conj(v),v),integ=q=>[...mul(normPoly,q)].reduce((a,[k,v])=>a+v*gm(k),0n),G=integ(p([0,1n]));
let gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n},R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},A=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>R(a[0]*b[0],a[1]*b[1]),S=(a,b)=>A(a,[-b[0],b[1]]),Div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),str=x=>x.map(String).join('/'),cmp=(a,b)=>a[0]*b[1]<b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0;
function norm(d,k){let den=BigInt(k)*36n**BigInt(d);for(let i=0;i<d;i++)den*=BigInt(7+i);return G*den}
let mu=R(integ(D),norm(2,4)),d2=R(integ(mul(D,D)),norm(4,16)),varD=S(d2,M(mu,mu));if(mu[0]<=0n||varD[0]<0n)throw Error('moments');
let beta2=R(2025,112),penalty=Div(M(beta2,A(varD,Div(M(mu,mu),R(4)))),R(28)),delta2=M(beta2,M(mu,mu)),old=R(12128417030075535n,10n**15n),poly=x=>S(M(R(2),M(x,M(S(x,old),S(x,old)))),delta2),lo=12128417030075535n,hi=14n*10n**15n;if(poly(R(lo,10n**15n))[0]>0n||poly(R(hi,10n**15n))[0]<=0n)throw Error('root bracket');while(hi-lo>1n){let m=(lo+hi)/2n;if(poly(R(m,10n**15n))[0]<=0n)lo=m;else hi=m}
let phy=M(R(7,25),S(A(R(1),R(lo,10n**15n)),penalty)),tick=phy[0]*10n**15n/phy[1];
return{rank:P.length,P:P.map(v=>[...v].map(([k,c])=>[ex(k),String(c)])),G:String(G),rawD:String(integ(D)),rawD2:String(integ(mul(D,D))),dDen:String(norm(2,4)),d2Den:String(norm(4,16)),mu:str(mu),d2:str(d2),varD:str(varD),penalty:str(penalty),delta2:str(delta2),root:[String(lo),String(hi)],rootSigns:[str(poly(R(lo,10n**15n))),str(poly(R(hi,10n**15n)))],phys:str(phy),tick:String(tick)}
}

console.log(JSON.stringify({rankByBidegree:[0,1,2].map(d=>basisL0Even(d).P.length),rows:computeN4Even()},null,2));
