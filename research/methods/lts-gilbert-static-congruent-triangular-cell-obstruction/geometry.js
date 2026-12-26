function prove(){
const assert=(x)=>{if(!x)throw Error("assert")}, S=10n**12n,ceil=(a,b)=>(a+b-1n)/b,root=n=>{if(n<0n)throw Error("sqrt");if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}},up=n=>{let r=root(n);return r*r===n?r:r+1n};
// Hex vertices scaled x by sqrt3 R/2, y by R/2.
const V=[[1,1],[0,2],[-1,1],[-1,-1],[0,-2],[1,-1]],cent=[[2,0],[1,3],[-1,3],[-2,0],[-1,-3],[1,-3]];
const pairs=cent.map(([a,b])=>{let max=0,witness=null;for(const [i,v] of V.entries())for(const [j,w] of V.entries()){let x=a+w[0]-v[0],y=b+w[1]-v[1],q=3*x*x+y*y;if(q>max){max=q;witness=[i,j]}}assert(max===52);return {neighbor:[a,b],maxNumerator:max,witness}});
const add=(x,y)=>[x[0]*y[1]+y[0]*x[1],x[1]*y[1]], atan=(q,n)=>{let z=[0n,1n];for(let j=0n;j<=BigInt(n);j++)z=add(z,[j%2n?-1n:1n,(2n*j+1n)*q**(2n*j+1n)]);return z},pl=add(atan(2n,15),atan(3n,15)),pu=add(atan(2n,16),atan(3n,16));assert(4n*pl[0]*100000n>314159n*pl[1]&&4n*pu[0]*100000n<314160n*pu[1]);
const d=987n*S/2000n,N=4096n,piU=3141600000000n,piL=3141590000000n,sqrt3=up(3n*S*S);
assert(sqrt3*sqrt3>=3n*S*S);
const fundNum=sqrt3*d*d,fundDen=2n*S*S*S;let sum=0n,lo=0n;
for(let i=1n;i<=N;i++){const t=ceil(piU*i,6n*N),t2=t*t,t4=t2*t2,t6=t4*t2,D=720n*S**6n,M=D-360n*t2*S**4n+30n*t4*S*S-t6;const c=M*S/D;assert(c>0n&&c<=S);let R=up(S*S-d*d+ceil(d*d*c*c,S*S))-d*c/S;assert(R>0n);sum+=R*R}
const areaNum=piU*sum,areaDen=4n*N*S**3n;
assert(1000n*fundNum<211n*fundDen&&1000n*areaNum<211n*areaDen);
// log 2 = 2 atanh(1/3), positive partial terms. 3.285*.211 = .693135.
let a=0n,b=1n;for(let j=0n;j<12n;j++){const q=(2n*j+1n)*3n**(2n*j+1n);a=a*q+2n*b;b*=q}
assert(a*1000000n>693135n*b);
assert(3285n*211n===693135n);
return {pairs,d:"987/2000",fund:[String(fundNum),String(fundDen)],differenceAreaQuarter:[String(areaNum),String(areaDen)],areaCap:"211/1000",ln2lower:[String(a),String(b)],lambdaObstruction:"657/200",N:String(N),piUpper:String(piU)+"/"+String(S)}
}