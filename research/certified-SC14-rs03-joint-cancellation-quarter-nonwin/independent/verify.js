function audit(rows){
const D=10n**14n,S=10n**30n,gcd=(a,b)=>{a=a<0n?-a:a;while(b){[a,b]=[b,a%b]}return a},r=(a,b=1n)=>{if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]},add=(a,b)=>r(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>r(a[0]*b[0],a[1]*b[1]),div=(a,b)=>r(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b),tick=(a,up)=>String((up?ceil:floor)(a[0]*S,a[1])),ext=a=>[a.reduce((x,y)=>cmp(x,y)<0n?x:y),a.reduce((x,y)=>cmp(x,y)>0n?x:y)],interval=a=>ext(a).map((x,i)=>tick(x,i)),out=[];
let th=[r(12n*130773167904650n,D),r(12n*130773167904674n,D)],fh=[r(9n*150359892053025n,D),r(9n*150359892059070n,D)],f2=r(4n*355492819450931n,D),f4=r(16n*79089165438728n,D),l=r(9n*149455140921295n,D);
for(let [j,U] of [149744552114049n,149756153062972n].entries()){
let u=r(9n*U,D),ts=[],vs=[],As=[],Ds=[],Bs=[],Cs=[],vertices=[];for(let F of [l,u]){
let low=sub(mul(r(3n),f2),mul(r(2n),F)),high=sub(mul(r(4n),F),mul(r(3n),f4));if(cmp(low,high)>0n)throw Error("empty");for(let t of [low,high]){let v=div(sub(F,t),r(3n,10n));ts.push(t);vs.push(v);let cr=[];for(let h of th)for(let f of fh){let A=sub(t,h),delta=sub(f,F),B=add(A,delta),C=div(A,B);if(A[0]<=0n||delta[0]<=0n||B[0]<=0n)throw Error("positivity");As.push(A);Ds.push(delta);Bs.push(B);Cs.push(C);cr.push(C)}vertices.push({F:F.map(String),t:t.map(String),ratio:interval(cr)})}}
let [al,au]=ext(As),[dl,du]=ext(Ds),ind=[div(al,add(al,du)),div(au,add(au,dl))],gain=sub(ext(Cs)[0],ind[0]),phys=(a,k)=>interval(a.map(x=>mul(x,k)));
let p={t:interval(ts),v:interval(vs),A:interval(As),Delta:interval(Ds),B:interval(Bs),ratio:interval(Cs),independent:interval(ind),gain:tick(gain,0),physical:{kin:phys(ts,r(100n,9n)),V:phys(vs,r(10n,3n)),A:phys(As,r(100n,9n)),Delta:phys(Ds,r(100n,9n)),B:phys(Bs,r(100n,9n))},vertices};
for(let k of ["t","v","A","Delta","B","ratio","independent"])if(BigInt(p[k][0])<BigInt(rows[j][k][0])*1000000n||BigInt(p[k][1])>BigInt(rows[j][k][1])*1000000n)throw Error(k);
for(let k of Object.keys(p.physical))if(BigInt(p.physical[k][0])<BigInt(rows[j].physical[k][0])*1000000n||BigInt(p.physical[k][1])>BigInt(rows[j].physical[k][1])*1000000n)throw Error(k);
if(BigInt(p.gain)<BigInt(rows[j].gain)*1000000n)throw Error("gain");
out.push(p)
}return out
}
// audit(authorRows), returns 10^30 directed bounds.
