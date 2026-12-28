function rank2(R){
const S=10n**24n,vl=1329807601338108926466375n,vu=1329807601338108926466593n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),sqrt=n=>{if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}},norm=p=>p[0]**2+p[1]**2,dist=(a,b)=>(a[0]-b[0])**2+(a[1]-b[1])**2;
let ks=[];for(let i=-2;i<=2;i++)for(let j=-2;j<=2;j++)if(i*i+j*j<=2)ks.push([i,j]);
let cache=new Map;function c(d){if(d<=0)throw Error("zero transfer");if(!cache.has(d)){let z=sqrt(S*S/BigInt(d));cache.set(d,[fl(vl*z,S),ce(vu*(z+1n),S)])}return cache.get(d)}
let Bop=0n,Bsame=0n,Csame=0n,Cop=0n,nop=0,nsame=0,dsum=0,holes=0,check=0;
for(let i=0;i<ks.length;i++)for(let j=0;j<ks.length;j++){let a=ks[i],b=ks[j],same=i<j;if(same){dsum+=2*dist(a,b);holes+=2}
for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++){let p=[x,y],r=[a[0]+b[0]-x,a[1]+b[1]-y];if(norm(p)<=2||norm(r)<=2||Math.max(...r.map(Math.abs))>R)continue;let d=dist(p,a),v=c(d),K=norm(p)+norm(r)-norm(a)-norm(b);if(K<=0)throw Error("kinetic");Bop+=ce(v[1]*v[1],S);Cop+=ce(v[1]*v[1],S*BigInt(K));nop++;if(same&&(p[0]<r[0]||p[0]===r[0]&&p[1]<r[1])){let w=c(dist(r,a)),lo=v[0]-w[1],hi=v[1]-w[0],sq=lo*lo>hi*hi?lo*lo:hi*hi;Bsame+=2n*ce(sq,S);Csame+=2n*ce(sq,S*BigInt(K));nsame+=2;check++}
}}
if(holes!==72||dsum!==216)throw Error("hole counts "+holes+" "+dsum);
// Tail M=R-1, c=2-8/M. opposite sum integral and same antisymmetry.
let M=BigInt(R),cnum=2n*M-6n,V2=ce(vu*vu,S),tailOp=ce(81n*V2*4n*M,cnum*(M-1n)**2n),tailSame=ce(V2*BigInt(dsum)*M**3n,cnum*(M-3n)**2n*(M-1n)**4n),tailGeneric=ce(153n*V2*4n*M,cnum*(M-1n)**2n);
return Object.fromEntries(Object.entries({R,nop,nsame,holes,dsum,check,Bop,Bsame,B:Bop+Bsame,Cop,Csame,tailOp,tailSame,tail:tailOp+tailSame,tailGeneric}).map(([k,v])=>[k,String(v)]))
}return rank2;