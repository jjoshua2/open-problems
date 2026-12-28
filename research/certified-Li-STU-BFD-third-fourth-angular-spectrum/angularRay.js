function angularRay(z,qs,l,singular){
const S=10n**30n,U=4000n,fl=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),ce=(n,d)=>-fl(-n,d),abs=n=>n<0n?-n:n,ang=BigInt(l*(l+1)/2),Q=qs.map(q=>q.map(BigInt)),mat=[];
for(let i=0;i<Q.length;i++)for(let j=i;j<Q.length;j++){let N=0n,L=0n,H=0n;for(let k=0;k<z.cells.length;k++){let c=z.cells[k],x=BigInt(c.i0),y=BigInt(c.i1),h=y-x,a=Q[i][k],b=Q[i][k+1],d=Q[j][k],e=Q[j][k+1],da=b-a,db=e-d,A=a*d,B=a*db+d*da,C=da*db,v=(l===1?c.pHi:c.localHi||c.pHi),p=BigInt(v[0]),t=BigInt(v[1])-p;
N+=h*(2n*a*d+a*e+b*d+2n*b*e);
const add=(n,d)=>{L+=fl(n,d);H+=ce(n,d)};
add(S*U*da*db,2n*h);add(h*(12n*A*p+6n*(A*t+B*p)+4n*(B*t+C*p)+3n*C*t),12n*U);
if(k===0){if(a||d)throw Error("origin");add(S*U*ang*b*e,h);if(singular)add(-S*b*e,2n)}
else add(h*U*S*ang*((6n*A+2n*B+C)*y*y+(6n*A+4n*B+3n*C)*x*x),12n*x*x*y*y);
}mat.push({i,j,N:String(N),L:String(L),H:String(H)})}
if(Q.length===1){const x=mat[0];return{mat,upper12:String(ce(BigInt(x.H)*6n*U*10n**12n,BigInt(x.N)*S))}}
let [a,b,c]=mat.map(x=>({N:BigInt(x.N),L:BigInt(x.L),H:BigInt(x.H)})),gram=a.N*c.N-b.N*b.N;if(gram<=0n)throw Error("Gram");function gate(E){let e=BigInt(E)*10n**24n,lo=v=>e*v.N-6n*U*v.H,hi=v=>e*v.N-6n*U*v.L,x=lo(a),y=lo(c),p=lo(b),q=hi(b),w=abs(p)>abs(q)?abs(p):abs(q),det=x*y-w*w;return{E,diag:[String(x),String(y)],off:[String(p),String(q)],det:String(det),pass:x>0n&&y>0n&&det>0n}}let left=-90000,right=-26000;if(gate(left).pass||!gate(right).pass)throw Error("bracket");while(right-left>1){let m=Math.floor((left+right)/2);if(gate(m).pass)right=m;else left=m}return{mat,gram:String(gram),good:gate(right),bad:gate(left)}
}