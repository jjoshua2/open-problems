function pairTransfer(L,P,Q,h,exact=false){let N=L*L,S=1<<L,K=2*S,z=exact?0n:0,o=exact?1n:1,I=exact?BigInt:Number,A=exact?Array:Float64Array;
let w=[P,Q].map(([p,q])=>exact?[BigInt(p*p),BigInt(q*q),BigInt(p*q)]:[1,(q/p)*(q/p),q/p]);let B=2*L*(L-1);
function part(hole,mark){let hf=o;function edge(r,c,a,b,t){if(r*L+c===hole||a*L+b===hole){hf*=w[t][2];return[o,o]}return w[t]}
let F=new A(S),D=mark?new A(S):null;let row=Array.from({length:L-1},(_,c)=>edge(0,c,0,c+1,0));for(let x=0;x<S;x++){let v=o,m=0;for(let c=0;c<L-1;c++){let b=((x>>c)^(x>>(c+1)))&1;v*=row[c][b];m+=1-b}F[x]=v;if(mark)D[x]=v*I(m);}
for(let r=1;r<L;r++){
let V=Array.from({length:L},(_,j)=>edge(r-1,j,r,j,0)),H=Array.from({length:L},(_,j)=>j?edge(r,j-1,r,j,0):[o,o]),DL=Array.from({length:L},(_,j)=>j?edge(r-1,j-1,r,j,1):[o,o]),DR=Array.from({length:L},(_,j)=>j<L-1?edge(r-1,j+1,r,j,1):[o,o]);
let f=new A(K),d=mark?new A(K):null;
for(let x=0;x<S;x++)for(let b=0;b<2;b++){let i=x*2+b,m=1-((x&1)^b),v=V[0][(x&1)^b]*DR[0][((x>>1)&1)^b];f[i]=F[x]*v;if(mark)d[i]=(D[x]+F[x]*I(m))*v}
for(let j=1;j<L;j++){let ff=new A(K).fill(z),dd=mark?new A(K).fill(z):null,mask=1<<j;for(let x=0;x<K;x++){let oldLeft=(x>>j)&1,old=(x>>(j+1))&1,oldRight=(x>>(j+2))&1,newLeft=(x>>(j-1))&1;
for(let b=0;b<2;b++){let i=(x&~mask)|(b<<j),vv=V[j][old^b]*H[j][newLeft^b]*DL[j][oldLeft^b]*DR[j][oldRight^b];ff[i]+=f[x]*vv;if(mark)dd[i]+=(d[x]+f[x]*I(2-(old^b)-(newLeft^b)))*vv;}}
f=ff;d=dd}
F=new A(S);D=mark?new A(S):null;for(let x=0;x<S;x++){F[x]=f[x]+f[x+S];if(mark)D[x]=d[x]+d[x+S];}}
let Z=F.reduce((a,b)=>a+b,z),M=mark?D.reduce((a,b)=>a+b,z):z;return[Z,M,hf]}
let[Z,M]=part(-1,true),X=z,holes=[];for(let r=0;r<Math.ceil(L/2);r++)for(let c=r;c<Math.ceil(L/2);c++){let orbit=new Set;for(let i of [r,L-1-r])for(let j of [c,L-1-c]){orbit.add(i*L+j);orbit.add(j*L+i)}let [u,_,hf]=part(r*L+c,false);X+=u*hf*I(orbit.size);holes.push([r,c,orbit.size,String(u),String(hf)])}
if(exact){let hn=BigInt(h[0]),hd=BigInt(h[1]);return{Z:String(Z),M:String(M),X:String(X),num:String(hd*(BigInt(B)*Z-2n*M)-hn*X),den:String(hd*BigInt(N)*Z),holes}}
return{e:(B-2*M/Z-(h[0]/h[1])*X/Z)/N,Z,M,X};}

if(typeof module!=="undefined")module.exports={pairTransfer};
