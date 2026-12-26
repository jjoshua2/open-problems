function entropy(){const gcd=(a,b)=>{a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a||1n},Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],one=Q(1),zero=Q(0),D=10n**30n,fmt=x=>x.join("/");
function floor(a){let n=a[0]*D,b=a[1];return Q(n>=0n?n/b:-((-n+b-1n)/b),D)}function ceil(a){return mul(Q(-1),floor(mul(Q(-1),a)))}
function small(x){let z=div(sub(x,one),add(x,one)),z2=mul(z,z),t=z,s=zero;for(let k=0;k<60;k++){s=add(s,div(t,Q(2*k+1)));t=mul(t,z2)}let lo=mul(Q(2),s),hi=add(lo,div(mul(Q(2),t),mul(Q(121),sub(one,z2))));return[lo,hi]}
function ln(x){let neg=lt(x,one);if(neg)x=div(one,x);let k=0;while(lt(Q(2),x)){x=div(x,Q(2));k++}let a=small(x),b=small(Q(2)),lo=add(a[0],mul(Q(k),b[0])),hi=add(a[1],mul(Q(k),b[1]));return neg?[floor(mul(Q(-1),hi)),ceil(mul(Q(-1),lo))]:[floor(lo),ceil(hi)]}
function A(x,y){return[add(x[0],y[0]),add(x[1],y[1])]}function S(x,y){return[sub(x[0],y[1]),sub(x[1],y[0])]}function M(x,y){return y[0]>=0n?[mul(x[0],y),mul(x[1],y)]:[mul(x[1],y),mul(x[0],y)]}
let a=M(ln(Q(10)),Q(2,3)),d=S(ln(Q(6)),M(ln(Q(10)),Q(1,3))),c=S(S(ln(Q(36)),M(a,Q(1,2))),M(d,Q(1,4)));
let rap=ln(Q(3*6,10+2)),ptap=ln(Q(10+2,3*(6+10+2))),Aap=A(A(c,ptap),M(rap,Q(1,4))),h=S(d,rap);
let rside=ln(Q(3*(6+3*10),3*6+10+8)),ptside=ln(Q(3*6+10+8,12*(6+10+2))),Aend=A(A(c,ptside),M(rside,Q(1,4)));
let ap=M(ln(Q(3)),Q(2,3)),pathA=S(ln(Q(10,3)),M(ap,Q(1,2))),cs=M(S(A(M(a,Q(3)),ap),rside),Q(1,4)),cd=M(A(h,M(d,Q(2))),Q(1,2)),b=M(cs,Q(5,4)),delta=S(cd,b);if(!lt(zero,delta[0]))throw Error("delta");
let aa=A(M(A(A(Aap,pathA),M(Aend,Q(2))),Q(1,4)),M(delta,Q(1,8)));
let safeA=ceil(add(aa[1],mul(sub(b[1],b[0]),Q(21,40)))),safeB=floor(b[0]);return {A:fmt(safeA),b:fmt(safeB),Ainterval:aa.map(fmt),binterval:b.map(fmt),delta:delta.map(fmt),classEntropy:fmt(add(safeA,mul(safeB,Q(-17,40))))}}

console.log(JSON.stringify(entropy()));