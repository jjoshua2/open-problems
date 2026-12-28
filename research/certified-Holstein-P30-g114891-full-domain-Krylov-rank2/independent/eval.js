function certifyIndependent(rows,old,ref,lock){
const K=1600000000000n,D=2n*K*K,G=114891252931n,R=10n**140n,T=10n**12n,F=10n**40n,sh=3147n*T/1000n;
const insist=(x,m)=>{if(!x)throw Error(m)};
function fl(x,y){insist(y>0n,"den");return x>=0n?x/y:-((-x+y-1n)/y)}
const ce=(x,y)=>-fl(-x,y),plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],prod=(a,b)=>{let values=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return [values.reduce((a,b)=>a<b?a:b),values.reduce((a,b)=>a>b?a:b)]};
const negate=x=>[-x[1],-x[0]],sc=(a,c)=>c>=0n?[a[0]*c,a[1]*c]:[a[1]*c,a[0]*c];
const cache=new Map,exRef=new Map(ref.exp.map(([d,l,u])=>[d,[BigInt(l)*F,BigInt(u)*F]]));
function exp(d){if(cache.has(d))return cache.get(d);let n=G*G*BigInt(d),div=128n*D,lo=R,hi=R,tl=R,th=R;
for(let k=1n;k<=220n;k++){tl=fl(tl*n,k*div);th=ce(th*n,k*div);lo+=tl;hi+=th;}
insist(2n*n<222n*div,"Taylor tail");hi+=ce(2n*th*n,221n*div);
// reciprocal then directed squares, e^(-x/128)^128
let l=fl(R*R,hi),u=ce(R*R,lo);for(let i=0;i<7;i++){l=fl(l*l,R);u=ce(u*u,R)}
let a=exRef.get(d);insist(a&&l>=a[0]&&u<=a[1],"exp nested "+d);let o=[l,u];cache.set(d,o);return o;}
function weighted(t){let s=[0n,0n];for(let [d,c]of t.groups)s=plus(s,sc(exp(d),BigInt(c)));return s}
const N0=sc(old.N.map(BigInt),F),N1=sc(old.J.map(BigInt),F),N2=weighted(rows[0]),N3=weighted(rows[1]);
const S=[sc(N0,D*D),sc(N1,D),N2],J=[sc(N1,D*D),sc(N2,D),N3];
for(const [name,a,b] of [["S",S,ref.S],["H",J,ref.H]])for(let j=0;j<3;j++){const v=sc(b[j].map(BigInt),F);insist(a[j][0]>=v[0]&&a[j][1]<=v[1],"matrix nested "+name+j)}
function minors(M){const det=plus(prod(M[0],M[2]),negate(prod(M[1],M[1])));insist(M[0][0]>0n&&M[2][0]>0n&&det[0]>0n,"positive pencil fail");return [M[0][0],M[2][0],det[0]]}
const gram=minors(S),q=ref.q.map(BigInt),quad=M=>plus(plus(sc(M[0],q[0]**2n),sc(M[1],2n*q[0]*q[1])),sc(M[2],q[1]**2n));
const N=quad(S),H=quad(J);insist(N[0]>0n&&H[1]<0n,"ray");const E=[fl(T*H[0],D*N[0])-sh,ce(T*H[1],D*N[1])-sh];insist(E.map(String).join()===ref.E.join(),"author energy bracket");
function gate(e){let M=J.map((x,i)=>plus(sc(x,T),sc(S[i],-D*(e+sh))));return {tick:e,minors:minors(M)}}
const strict=[gate(E[0]),gate(E[0]-1n)];
const Eold=[-3151580913577n,-3151580913576n],ED=-3151794355565601n;
const strictGain=Eold[0]-E[1],gainU=Eold[1]-E[1],oldDeficit=1000n*Eold[1]-ED,newDeficit=1000n*E[1]-ED;
insist(strictGain>=5000000n,"primary");insist(4n*1000n*strictGain>=oldDeficit,"stretch even strict gain");
const closureFrac=[1000n*strictGain,oldDeficit],closureFracUpper=[1000n*gainU,oldDeficit];
const book={D,N0,N1,N2,N3,exp:[...cache].sort((a,b)=>a[0]-b[0]).map(([d,[l,u]])=>[d,l,u]),S,J,gram,q,N,H,E,strict,strictGain,gainU,oldDeficit,newDeficit,closureFrac,closureFracUpper,closurePercentLowerTicks:fl(100n*10n**12n*closureFrac[0],closureFrac[1]),closurePercentUpperTicks:ce(100n*10n**12n*closureFracUpper[0],closureFracUpper[1]),expCount:cache.size,gainPass:true,stretchPass:true};
return JSON.parse(JSON.stringify(book,(_,x)=>typeof x==="bigint"?String(x):x))
}