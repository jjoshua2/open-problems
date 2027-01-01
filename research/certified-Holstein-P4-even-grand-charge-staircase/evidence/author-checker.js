// Standalone exact BigInt endpoint checker. No source fetch or solver.
const D=10n**12n, P=2n*D;
const t=s=>{let sign=s.startsWith("-")?-1n:1n;let [a,b=""]=s.replace(/^-/,"").split(".");if(b.length>12)throw Error("precision");return sign*(BigInt(a)*D+BigInt(b.padEnd(12,"0")));};
const eq=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
const guard=(x,msg)=>{if(!x)throw Error(msg);};
const e={0:[0n,0n],1:[-3n*D,null],2:[t("-6.121686405711"),t("-6.121284049665")],3:[t("-7.658781581532"),t("-7.658263759674")],4:[t("-10.291988663598"),t("-10.291988663597")],8:[-16n*D,-16n*D]};
const PH=(j,x)=>x===null?null:x+(4n*BigInt(j)-16n)*D;
for(let j=1;j<=3;j++)e[8-j]=e[j].map(x=>PH(j,x));
for(let j=0;j<=8;j++)guard(eq(e[j],e[8-j].map(x=>PH(8-j,x))),"PH involution");
guard(eq(e[8],e[0].map(x=>PH(0,x))),"extremes");guard(PH(0,0n)!==16n*D,"wrong PH sign");
const old4=[t("-10.293286019729"),t("-10.291705981569")];
const binding=X=>[2n*e[3][0]-e[2][1]-X[1],2n*e[3][1]-e[2][0]-X[0]];
const pairgap=X=>[e[6][0]+e[2][0]-2n*X[1],e[6][1]+e[2][1]-2n*X[0]];
const oldB=binding(old4),oldD=pairgap(old4),newB=binding(e[4]),newD=pairgap(e[4]);
guard(eq(oldB,[t("1.095426868170"),t("1.098444906092")]),"prior B");guard(eq(oldD,[t("0.340039151716"),t("0.344003940128")]),"prior D2");
const nested=(a,b)=>b[0]<=a[0]&&a[1]<=b[1];
guard(nested(e[4],old4)&&nested(newB,oldB)&&nested(newD,oldD),"strong nested");
const m={},s={},w={},win={};
for(const j of [1,3,5,7]){m[j]=2n*e[j][0]-e[j-1][1]-e[j+1][1];guard(m[j]>=P/20n,"odd material");}
guard(m[1]===m[7]&&m[3]===m[5]&&m[3]===newB[0],"odd mirror and B");
for(const j of [1,3,5,7])guard(2n*e[j][0]-e[j-1][0]-e[j+1][0]>m[j],"lower-even chord is invalid optimistic");
for(const k of [0,2,4,6]){s[k]=[e[k+2][0]-e[k][1],e[k+2][1]-e[k][0]];guard(s[k][0]<=s[k][1]&&s[k][1]-s[k][0]<=P/1000n,"cross width");}
const mirror=a=>[-4n*P-a[1],-4n*P-a[0]];
guard(eq(s[6],mirror(s[0]))&&eq(s[4],mirror(s[2])),"slope PH");
for(const k of [2,4,6]){w[k]=[e[k+2][0]+e[k-2][0]-2n*e[k][1],e[k+2][1]+e[k-2][1]-2n*e[k][0]];win[k]=[s[k-2][1],s[k][0]];guard(w[k][0]===win[k][1]-win[k][0]&&w[k][0]>=P/10n,"strict even convex");}
guard(eq(w[2],w[6])&&eq(w[4],newD),"width PH and pairgap"); // w ticks P=2D, pairgap ticks D
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const f=(a,d=P)=>{const g=gcd(a,d);return String(a/g)+"/"+String(d/g)};
const obj=(a,d=P)=>Object.fromEntries(Object.entries(a).map(([k,v])=>[k,Array.isArray(v)?v.map(x=>x===null?null:f(x,d)):f(v,d)]));
return {E:obj(e,D),odd:obj(m),crossings:obj(s),cross_width:obj(Object.fromEntries(Object.entries(s).map(([k,v])=>[k,v[1]-v[0]]))),plateau_width:obj(w),guaranteed_windows:obj(win),oldB:oldB.map(x=>f(x,D)),oldD2:oldD.map(x=>f(x,D)),newB:newB.map(x=>f(x,D)),newD2:newD.map(x=>f(x,D)),gates:"PASS"};