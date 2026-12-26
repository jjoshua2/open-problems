function altEwald(){
 const D=10n**300n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b);
 const R=(a,b=1n)=>[fl(BigInt(a)*D,BigInt(b)),ce(BigInt(a)*D,BigInt(b))],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>{let z=a.flatMap(x=>b.map(y=>x*y)).sort((x,y)=>x<y?-1:x>y?1:0);return[fl(z[0],D),ce(z.at(-1),D)]},div=(a,b)=>{if(b[0]<=0n)throw Error("div");let lo=a.flatMap(x=>b.map(y=>fl(x*D,y))),hi=a.flatMap(x=>b.map(y=>ce(x*D,y)));return[lo.reduce((a,b)=>a<b?a:b),hi.reduce((a,b)=>a>b?a:b)]};
 let sqrt=n=>{let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let z=(x+n/x)/2n;if(z>=x)return x;x=z}},sq=a=>[sqrt(a[0]*D),sqrt(a[1]*D)+1n];
 function atan(q){let z=R(1,q),term=z,sum=R(0);for(let j=0;j<600;j++){sum=add(sum,j%2?neg(div(term,R(2*j+1))):div(term,R(2*j+1)));term=div(term,R(q*q))}return[sum[0],sum[1]+div(term,R(1201))[1]]}
 // atan(1/2)+atan(1/3)=π/4, alternative Machin decomposition
 let pi=mul(R(4),add(atan(2),atan(3))),rt=sq(pi),inv=div(R(1),rt),a=R(5,4),b=R(4,5),E=neg(mul(add(a,b),inv)),hist=new Map();
 for(let i=-5;i<=5;i++)for(let j=-5;j<=5;j++)if(i||j){let m=i*i+j*j;hist.set(m,(hist.get(m)||0)+1)}
 function term(m,s){let z=mul(pi,R(m)),x=mul(mul(s,s),z),t=R(1),sum=t;
  for(let k=1;k<=1000;k++){t=div(mul(t,x),R(k));let u=div(t,R(2*k+1));sum=add(sum,k%2?neg(u):u)}
  sum[0]-=div(div(mul(t,x),R(1001)),R(2003))[1];
  let v=sub(div(R(1),sq(z)),mul(mul(mul(R(2),s),inv),sum));if(v[0]<0n)throw Error("negative erfc");return v}
 for(let [m,c] of hist)E=add(E,mul(R(c,2),add(term(m,a),term(m,b))));
 // both exponents α²π and π/α²>2; e²>7; shell 8k, denominator sqrtπ π * min(α,1/α)>4;
 // k>=6 means 8/(k*4)<=1/3<2, use crude2. k²≥36+13(k-6).
 if(mul(mul(b,b),pi)[0]<=2n*D||mul(mul(a,a),pi)[0]<=2n*D||mul(mul(pi,rt),b)[0]<=4n*D)throw Error("tail constants");
 let ex=R(0),t=R(1);for(let k=0;k<=8;k++){if(k)t=div(mul(t,R(2)),R(k));ex=add(ex,t)}if(ex[0]<=7n*D)throw Error("e2");
 let tail=div(R(2,7n**36n),sub(R(1),R(1,7n**13n)));E[1]+=tail[1];return{scale:String(D),pi:pi.map(String),E:E.map(String),tail:tail.map(String),shells:hist.size}
}