
function exactCount(){
const S=10n**120n,T=10n**15n,fl=(a,b)=>a/b-(a<0n&&a%b?1n:0n),ce=(a,b)=>-fl(-a,b),R=(a,b=1n)=>[fl(BigInt(a)*S,BigInt(b)),ce(BigInt(a)*S,BigInt(b))],A=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[1],a[1]-b[0]],mn=(a,b)=>a<b?a:b,mx=(a,b)=>a>b?a:b,M=(a,b)=>{let z=a.flatMap(x=>b.map(y=>x*y));return[fl(z.reduce(mn),S),ce(z.reduce(mx),S)]},rt=n=>{if(n<0n)throw Error('negative sqrt');if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}},sqrt=a=>{let l=rt(a[0]*S),h=rt(a[1]*S);return[l,h*h===a[1]*S?h:h+1n]},sc=(a,k)=>[a[0]*BigInt(k),a[1]*BigInt(k)],str=a=>a.map(String),ticks=a=>[String(fl(a[0]*T,S)),String(ce(a[1]*T,S))];
let lam=sqrt(R(450,7)),c=sub(R(1,4),M(lam,R(1,128))),offset=M(lam,R(3,8));if(c[0]<=0n)throw Error('tangent positivity');let pole=A(sc(sqrt(c),10),offset),phys=M(R(7,25),A(R(1),pole));
// K=1 harmonic linear coordinates Xx,Xy,Zx,Zy. Under X reversal only Xx,Xy survive.
// Under rotation by π/2, standard 2D real rotation restricted to X pair has eigenvalues ±i.
// Exact symbolic complex eigenvector rows in Xx,Xy: [1, ±i], full linear harmonic dimensions by parity.
const complex=(a,b)=>[a,b],CM=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],CA=(a,b)=>[a[0]+b[0],a[1]+b[1]],eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
let J=[[0,-1],[1,0]],vectors=[];for(let l of [-1,1]){let v=[complex(1,0),complex(0,-l)],z=J.map(row=>row.reduce((s,x,j)=>CA(s,CM(complex(x,0),v[j])),[0,0])),e=complex(0,l);if(!z.every((x,j)=>eq(x,CM(e,v[j]))))throw Error('rotation');vectors.push({l,v,e})}
return{scale:String(S),lambda:str(lam),c:str(c),offset:str(offset),pole2:str(pole),physical:str(phys),poleTicks:ticks(pole),physicalTicks:ticks(phys),K1:{fullLinearDimension:4,exchangeOddDimension:2,complexLMinus1Rank:1,complexLPlus1Rank:1,vectors}};
}

console.log(JSON.stringify(exactCount(),null,2));
