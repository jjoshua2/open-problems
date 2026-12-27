
function exact(input){
const S=10n**70n,assert=(a,m)=>{if(!a)throw Error(m)},gcd=(a,b)=>{if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a},F=(a,b)=>a/b-(a<0n&&a%b?1n:0n),C=(a,b)=>-F(-a,b),Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}assert(b>0n,'rational denom');let g=gcd(a,b);return[a/g,b/g]},parse=x=>{let s=String(x),neg=s[0]==='-';if(neg)s=s.slice(1);let [a,b='']=s.split('.');return Q(BigInt((neg?'-':'')+a+b),10n**BigInt(b.length))},add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),sc=(a,b,c=1n)=>mul(a,Q(b,c)),sq=a=>mul(a,a),zero=Q(0),one=Q(1);
const I=a=>[F(a[0]*S,a[1]),C(a[0]*S,a[1])],iadd=(a,b)=>[a[0]+b[0],a[1]+b[1]],ineg=a=>[-a[1],-a[0]],isub=(a,b)=>iadd(a,ineg(b)),min=x=>x.reduce((a,b)=>a<b?a:b),max=x=>x.reduce((a,b)=>a>b?a:b),imul=(a,b)=>{let z=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[F(min(z),S),C(max(z),S)]},idiv=(a,b)=>{assert(b[0]>0n,'positive interval denom');return imul(a,[F(S*S,b[1]),C(S*S,b[0])])},isc=(a,b,c=1n)=>imul(a,I(Q(b,c)));
function root(x){if(x<2n)return x;let q=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let z=(q+x/q)/2n;if(z>=q)return q;q=z}}
function sqrt(a){assert(a[0]>=0n,'sqrt');let l=root(a[0]*S),h=root(a[1]*S);return[l,h+(h*h<a[1]*S?1n:0n)]}
function atan(n,N){let v=zero;for(let j=0;j<N;j++)v=add(v,Q(j%2?-1:1,BigInt(2*j+1)*BigInt(n)**BigInt(2*j+1)));return v}
let pi=[I(sub(sc(atan(5,60),16),sc(atan(239,61),4)))[0],I(sub(sc(atan(5,61),16),sc(atan(239,60),4)))[1]],oneI=[S,S],zeroI=[0n,0n],cache=new Map,coulCache=new Map;
function coul(A){let k=A.join('/');if(coulCache.has(k))return coulCache.get(k);assert(A[0]>0n,'positive charge exponent');let v=isc(sqrt(idiv(I(A),pi)),2);coulCache.set(k,v);return v}
function common(U,V){let k=U.join('/')+':'+V.join('/');if(cache.has(k))return cache.get(k);let uv=mul(U,V),S0=idiv(oneI,sqrt(I(mul(uv,sq(uv))))),c0=div(one,sc(U,2)),c1=div(one,sc(V,2)),coulU=coul(U),coulV=coul(V),coulPair=coul(div(uv,add(U,V))),entry={S0,c0,c1,coulU,coulV,coulPair};cache.set(k,entry);return entry}
function elem(p,q,i=-1,j=-1){let [a,b]=p,[c,d]=q,U=add(a,c),V=add(b,d),{S0,c0,c1,coulU,coulV,coulPair}=common(U,V),C=[c0,c1],K=add(sc(div(mul(a,c),U),3),sc(div(mul(b,d),V),3));if(i<0){let h=iadd(isub(isub(I(K),isc(coulU,2)),isc(coulV,2)),coulPair);return[S0,imul(S0,h)]}
let same=i===j,kin=zero,over=zero;
if(same){over=C[i];let ab=i===0?mul(a,c):mul(b,d);kin=add(mul(C[i],K),sc(mul(sq(C[i]),ab),4))}
let En=I(kin);if(same){let f0=i===0?sc(C[i],2,3):C[i],f1=i===1?sc(C[i],2,3):C[i];En=isub(isub(En,isc(imul(I(f0),coulU),2)),isc(imul(I(f1),coulV),2))}
let pairTerm=same?sub(C[i],div(sq(C[i]),sc(add(c0,c1),3))):div(mul(c0,c1),sc(add(c0,c1),3));En=iadd(En,imul(I(pairTerm),coulPair));return[imul(S0,I(over)),imul(S0,En)]}
let basis=input.basis.map(p=>{assert(p.length===3&&p[2]===0,'uncorrelated primitive');let [a,b]=p.map(parse);assert(a[0]>0n&&b[0]>0n,'positive primitive');return[a,b]}),dim=input.vecs.length;
assert(input.vecs.every(v=>v.q.length===basis.length&&v.q.every(Number.isSafeInteger)),'integer frozen vectors');assert(input.ell===0||input.ell===1,'L');assert(input.s===1||input.s===-1,'spatial symmetry');
const make=()=>Array.from({length:dim},()=>Array.from({length:dim},()=>zeroI)),G=make(),H=make();
for(let i=0;i<basis.length;i++)for(let j=0;j<=i;j++){let pi=basis[i],pj=basis[j],[s0,h0]=elem(pi,pj,input.ell===0?-1:0,input.ell===0?-1:0),[s1,h1]=elem(pi,[pj[1],pj[0]],input.ell===0?-1:0,input.ell===0?-1:1),s=iadd(s0,isc(s1,input.s)),h=iadd(h0,isc(h1,input.s));for(let k=0;k<dim;k++)for(let l=0;l<=k;l++){let q=BigInt(input.vecs[k].q[i])*BigInt(input.vecs[l].q[j]);if(i!==j)q+=BigInt(input.vecs[k].q[j])*BigInt(input.vecs[l].q[i]);G[k][l]=iadd(G[k][l],isc(s,q));H[k][l]=iadd(H[k][l],isc(h,q));}}
for(let i=0;i<dim;i++)for(let j=0;j<i;j++){G[j][i]=G[i][j];H[j][i]=H[i][j]}
function check(A){let M=A.map(r=>r.map(v=>v.slice())),piv=[];for(let i=0;i<M.length;i++){let p=M[i][i];piv.push(p.map(String));if(p[0]<=0n)return{pass:false,negative:p[1]<0n,piv};for(let j=i+1;j<M.length;j++)for(let k=i+1;k<=j;k++){M[j][k]=isub(M[j][k],idiv(imul(M[j][i],M[k][i]),p));M[k][j]=M[j][k]}}return{pass:true,piv}}
let gram=check(G);assert(gram.pass,'positive Gram');const rank=input.gates.map(({k,energy})=>{let A=G.slice(0,k).map((r,i)=>r.slice(0,k).map((v,j)=>isub(imul(I(parse(energy)),v),H[i][j])));return{k,energy,...check(A)}});
let E=idiv(H[0][0],G[0][0]);return{ell:input.ell,s:input.s,dim,pairs:basis.length*(basis.length+1)/2,primitive:basis.length*(basis.length+1),upper:String(C(E[1]*10n**12n,S)),lower:String(F(E[0]*10n**12n,S)),G:G.map(r=>r.map(v=>v.map(String))),H:H.map(r=>r.map(v=>v.map(String))),gram,rank,cachedPairs:cache.size,coulCount:coulCache.size,pi:pi.map(String)}
}


function spectral(rows){
let U=[-468615706431534198442314465555702936788334535730138296669655585389779881070155730412766207670434309183280546864507069834063702167499969n,161384362823461796117869290899838924705153642712617504869105449399377904984152873573481274704921387907823586650481164288623925059294065n],L=[-72593116857504900905025819n,25000000000000000000000000n],S=10n**12n,F=(a,b)=>a/b-(a<0n&&a%b?1n:0n),C=(a,b)=>-F(-a,b),assert=(x,m)=>{if(!x)throw Error(m)};
let up=C(U[0]*S,U[1]),lo=F(L[0]*S,L[1]),pole=-2500000000000n,threshold=-2000000000000n;
assert(up<pole&&up-lo>0n,"ground bounds");assert(rows.length===4,"LS sectors");
function belowThreshold(t){let [a,b='']=t.split('.');return BigInt(a+b)<-2n*10n**BigInt(b.length)}
let dim=0,entries=[];
for(let r of rows){let m=(2*r.ell+1)*(r.s===1?1:3),wins=r.rank.filter(v=>v.pass&&belowThreshold(v.energy)),d=Math.max(...wins.map(v=>v.k)),target=r.s===1&&r.ell===0?4:3;assert(d===target,"LS rank");assert(r.gram.pass&&r.rank.at(-1).negative,"negative stronger gate control");dim+=d*m;entries.push({ell:r.ell,s:r.s,sectorRank:d,multiplicity:m,count:d*m})}
let triplet=rows.find(r=>r.ell===0&&r.s===-1),tripletUp=BigInt(triplet.upper),upperGap=tripletUp-lo;assert(dim===49&&tripletUp<threshold-150000000000n,"bound multiplicity and triplet gate");
return{groundInterval12:[String(lo),String(up)],bareSecondPole12:String(pole),essentialThreshold12:String(threshold),firstGapLower12:String(pole-up),firstGapUpper12:String(upperGap),tripletUpper12:String(tripletUp),tripletBindingLower12:String(threshold-tripletUp),entries,boundStates:dim,excitedStates:dim-1};
}

const fs=require('fs'),inputs=JSON.parse(fs.readFileSync(process.argv[2],'utf8')),rows=inputs.map(exact);console.log(JSON.stringify({rows,spectral:spectral(rows)},null,2));
