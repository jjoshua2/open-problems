function audit(input){
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};
const R=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}let g=gcd(n,d);return [n/g,d/g]}, A=(x,y)=>R(x[0]*y[1]+y[0]*x[1],x[1]*y[1]), M=(x,y)=>R(x[0]*y[0],x[1]*y[1]), V=(x,y)=>R(x[0]*y[1],x[1]*y[0]), neg=x=>[-x[0],x[1]], num=x=>Number(x[0])/Number(x[1]), str=x=>x.join('/');
const Z=R(0), O=R(1);const P=(...a)=>new Map(a.map(([i,j,k,c])=>[[i,j,k].join(','),Array.isArray(c)?c:R(c)])), mon=(i,j,k,c=O)=>P([i,j,k,c]), sum=(...p)=>{let m=new Map;for(let q of p)for(let [k,c]of q){let x=A(m.get(k)||Z,c);if(x[0])m.set(k,x);else m.delete(k)}return m}, mul=(...p)=>p.reduce((a,b)=>{let m=new Map;for(let[k,c]of a)for(let[l,d]of b){let j=k.split(',').map(Number),h=l.split(',').map(Number),z=j.map((v,i)=>v+h[i]).join(','),x=A(m.get(z)||Z,M(c,d));if(x[0])m.set(z,x);else m.delete(z)}return m},mon(0,0,0)), sc=(p,c)=>mul(p,mon(0,0,0,c)), der=(p,i,beta=Z)=>{let m=new Map;for(let[k,c]of p){let a=k.split(',').map(Number);if(a[i]){let z=a.slice();z[i]--;m.set(z.join(','),M(c,R(a[i])))}}return i===0?sum(m,sc(p,neg(beta))):m};
let f=[1n];for(let i=1;i<100;i++)f[i]=f[i-1]*BigInt(i);let mem=new Map;const moment=(k,b)=>{let id=k+':'+str(b);if(mem.has(id))return mem.get(id);let[i,j,l]=k.split(',').map(Number),n=i+j+l+2;if(j<0||j+l+2<=0||n<0)throw Error(k);let x=R(f[n]*b[1]**BigInt(n+1),BigInt((j+1)*(j+l+2))*b[0]**BigInt(n+1));mem.set(id,x);return x}, I=(p,b)=>{let z=Z;for(let[k,c]of p)z=A(z,M(c,moment(k,b)));return z};
let S=mon(1,0,0),T=mon(0,1,0),U=mon(0,0,1),D0=sum(mul(S,S),sc(mul(T,T),R(-1))), W=sc(mul(D0,U),R(1,4)), B=sum(mul(S,S),mul(T,T),sc(mul(U,U),R(-1))), D2=sc(B,R(1,3)), D4=sc(mul(B,B),R(1,5)), // W cos cancellation.
one=mon(0,0,0), invu=mon(0,0,-1), cp=sc(sum(mul(S,S),sc(mul(U,U),R(-1))),R(2)), cm=sc(sum(mul(U,U),sc(mul(T,T),R(-1))),R(2)), // cp=D0(1+c), cm=D0(1-c)
Wcp=sc(mul(U,cp),R(1,4)), Wcm=sc(mul(U,cm),R(1,4)), Vw=sum(sc(mul(S,U),R(-2)),mul(W,invu)), beta=R(3,2), rate=R(3);
const basis=[one,S,U,mul(S,S),mul(S,U),mul(U,U),mul(T,T),mul(S,S,S)];
const trial=P(...JSON.parse(input).trials[0].coefficients.map(([i,j,k,c])=>[i,2*j,k,R(...c.split('/').map(BigInt))]));
const n0=I(mul(W,trial,trial),R(5)), L=R(-72593116857504900905025819n,25000000000000000000000000n), E=R(-10023011713786787238910874627172n,3451777965382951200969212793211n);
let G=[],H=[],K=[],b=[];
for(let i=0;i<basis.length;i++){let p=basis[i],x=[0,1,2].map(k=>der(p,k,beta));G[i]=[];H[i]=[];K[i]=[];b[i]=I(mul(W,D2,p,trial),R(4));
for(let j=0;j<basis.length;j++){let q=basis[j],y=[0,1,2].map(k=>der(q,k,beta));G[i][j]=I(mul(W,D2,p,q),rate);K[i][j]=I(mul(W,D4,p,q),rate);
let p2=[0,1,2].map(k=>der(y[k],k,beta)),su=der(y[0],2,beta),tu=der(y[1],2,beta);
let d=sum(...p2.map(a=>sc(mul(W,D2,p,a),R(-1))),sc(mul(S,U,D2,p,y[0]),R(-1)),mul(T,U,D2,p,y[1]),sc(mul(W,invu,D2,p,y[2]),R(-2)),sc(mul(Wcm,S,D2,invu,p,su),R(-1)),sc(mul(Wcp,T,D2,invu,p,tu),R(-1)),sc(mul(Wcp,S,p,y[0]),R(-1,3)),sc(mul(Wcm,T,p,y[1]),R(-1,3)),mul(Vw,D2,p,q));
H[i][j]=I(d,rate);
}}
return{norm:str(n0),G:G.map(r=>r.map(str)),H:H.map(r=>r.map(str)),K:K.map(r=>r.map(str)),b:b.map(str)};}