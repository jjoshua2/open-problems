function upper(z,Q){
const U=4000n,S=BigInt(z.S),T=10n**12n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),q=Q.map(BigInt),p=q.map((a,i)=>a*BigInt(z.nodes[i])/U),W=[7n,32n,12n,32n,7n];
for(let v of [q,p])if(v.length!==z.nodes.length||v[0]!==0n||v.at(-1)!==0n||v.some(x=>x<0n))throw Error("trial");
function one(v,l){let N=0n,H=0n,cent=0n;
for(let [i,c] of z.cells.entries()){let x=BigInt(c.i0),y=BigInt(c.i1),h=y-x,a=v[i],b=v[i+1],V=l?c.pHi:c.hi;
N+=h*(a*a+a*b+b*b);let e=0n,j=0n;for(let k=0n;k<=4n;k++){let L=(4n-k)*a+k*b,C=(4n-k)*V[0]+k*V[1];e+=W[Number(k)]*L*L*C;if(x)j+=W[Number(k)]*L*L*((4n-k)*y*y+k*x*x)}
H+=ce(U*(b-a)**2n*S,2n*h)+ce(h*e,64n*90n*U);
if(l)cent+=x?ce(h*U*S*j,64n*90n*x*x*y*y):ce(S*U*b*b,h);
}return{N,H,cent}}
function coul0(v){let P=0n,raw=0n;for(let [i,c] of z.cells.entries()){let x=BigInt(c.i0),y=BigInt(c.i1),h=y-x,a=v[i],b=v[i+1],d=b-a,m=h*(a*a+a*b+b*b);if(i===0)raw+=ce(6n*U*h*b**4n*S,5n);else{
let coeff=[P,3n*h*a*a,3n*h*a*d,h*d*d],integral=0n;
for(let j=0;j<4;j++)for(let k=0;k<4;k++)integral+=coeff[j]*coeff[k]*(420n/BigInt(j+k+1));
let num=420n*(x*(P+m)**2n-y*P*P)+h*integral;if(num<0n)throw Error("coul sign");raw+=ce(U*S*num,420n*x*y)
}P+=m;}return{N:P,raw}}
function multi(v,w,l){let L=0n,H=0n,N=0n,ML=0n,MH=0n;
for(let [i,c] of z.cells.entries()){let x=BigInt(c.i0),y=BigInt(c.i1),h=y-x,a=v[i],b=v[i+1],u=w[i],v1=w[i+1],m=h*(2n*a*u+a*v1+b*u+2n*b*v1);
if(!i){let n=72n*U*h*(b*v1)**2n*S,d=5n*(l+3n);L+=fl(n,d);H+=ce(n,d)}else{L+=fl(U*S*m*(2n*ML+m*x**l),y**(l+1n));H+=ce(2n*U*S*m*MH,x**(l+1n))+ce(U*S*m*m,x)}
N+=m;ML+=m*x**l;MH+=m*y**l;}return{N,L,H}}
const s=one(q,0),P=one(p,1),ss=coul0(q),pp=coul0(p),m1=multi(q,p,1n),m2=multi(p,p,2n);if(s.N!==ss.N||P.N!==pp.N||2n*P.N!==m2.N)throw Error("norm");
let ns=s.N,np=P.N,hs=[s.H*3n*U,ns*S],hp=[(P.H+P.cent)*3n*U,np*S],Jss=[ss.raw,ns*ns*S],Jpp=[pp.raw,np*np*S],F1=[m1.L,4n*S*ns*np],F2=[m2.H,4n*S*np*np];
const frac=(a,b)=>[a,b],sum=(a,b)=>[a[0]*b[1]+b[0]*a[1],a[1]*b[1]],scale=(a,b,c=1n)=>[a[0]*b,a[1]*c],tick=x=>ce(x[0]*T,x[1]);
let hss=sum(scale(hs,2n),Jss),hpp=sum(scale(sum(scale(hp,2n),Jpp),1n,3n),scale(F2,2n,15n)),cross=scale(F1,1n,3n);
function total(e){let d=1000000n;return tick(scale(sum(sum(scale(hss,d*d),scale(cross,2n*e*d)),scale(hpp,e*e)),3n,3n*d*d+e*e))}
let root=n=>{let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}};
let S0=tick(hs),P0=tick(hp),A0=tick(Jss),B0=tick(Jpp),d0=root(A0*B0);if(d0*d0<A0*B0)d0++;
let exLo=fl(m1.L*T,12n*S*ns*np),exHi=ce(m1.H*T,12n*S*ns*np),F2lo=fl(m2.L*T,4n*S*np*np);
return Object.fromEntries(Object.entries({s:S0,p:P0,Jss:A0,Jpp:B0,direct:d0,exchLo:exLo,exchHi:exHi,F2lo,triplet:S0+P0+d0-exLo,singlet:S0+P0+d0+exHi,tripletPP:2n*P0+B0-fl(F2lo,5n),trial:total(-376702n),control:total(0n),Ns:ns,Np:np}).map(([k,v])=>[k,String(v)]))
}
return upper;