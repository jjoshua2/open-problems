// Exact fixed endpoint-only spinless periodic6 staircase checker.
const D=10n**12n;
const t=s=>{let sign=s.startsWith("-")?-1n:1n;let [a,b=""]=s.replace(/^-/,"").split(".");if(b.length>12)throw Error("precision");return sign*(BigInt(a)*D+BigInt(b.padEnd(12,"0")));};
const eq=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
const req=(x,msg)=>{if(!x)throw Error(msg)};
const E={0:[0n,0n],1:[t("-3.146900000000"),t("-3.145855201729")],2:[t("-6"),t("-5.883572106275")],3:[t("-8.584423625567"),t("-8.584423625423")],6:[t("-13.5"),t("-13.5")]};
const PH=(j,x)=>x+9n*D*(2n*BigInt(j)-6n)/4n;
for(let j=1;j<3;j++)E[6-j]=E[j].map(x=>PH(j,x));
for(let j=0;j<=6;j++)req(eq(E[j],E[6-j].map(x=>PH(6-j,x))),"PH involution");
req(eq(E[6],E[0].map(x=>PH(0,x))),"extremes");
req(PH(0,0n)!==-16n*D,"reject spinful P4 PH");
const old3=[t("-8.584636000000"),t("-8.583800140734")];
const B=X=>[2n*E[2][0]-E[1][1]-X[1],2n*E[2][1]-E[1][0]-X[0]];
const D1=X=>[E[4][0]+E[2][0]-2n*X[1],E[4][1]+E[2][1]-2n*X[0]];
const D2=X=>[E[5][0]+E[1][0]-2n*X[1],E[5][1]+E[1][1]-2n*X[0]];
const oldB=B(old3),oldD1=D1(old3),oldD2=D2(old3),newB=B(E[3]),newD1=D1(E[3]),newD2=D2(E[3]);
req(eq(oldB,[t("-.270344657537"),t("-.035608212550")]),"old binding");
req(eq(oldD1,[t(".667600281468"),t(".902127787450")]),"old charge gap");
req(eq(oldD2,[t("1.873800281468"),t("1.877561596542")]),"old pair charge gap");
const nested=(a,b)=>b[0]<=a[0]&&a[1]<=b[1];req(nested(E[3],old3)&&nested(newB,oldB)&&nested(newD1,oldD1)&&nested(newD2,oldD2),"strong nesting");
req(oldB[1]<0n&&oldB[1]>-D/20n,"historical strict negative, .05 magnitude NONWIN preserved");
const a={},w={},win={};
for(let j=0;j<6;j++){a[j]=[E[j+1][0]-E[j][1],E[j+1][1]-E[j][0]];req(a[j][0]<=a[j][1]&&a[j][1]-a[j][0]<=12n*D/100n,"transition enclosure width");}
const mirror=x=>[-9n*D/2n-x[1],-9n*D/2n-x[0]];
for(let j=0;j<3;j++)req(eq(a[5-j],mirror(a[j])),"crossing reflection");
for(let j=1;j<6;j++){w[j]=[E[j+1][0]+E[j-1][0]-2n*E[j][1],E[j+1][1]+E[j-1][1]-2n*E[j][0]];win[j]=[a[j-1][1],a[j][0]];req(w[j][0]===win[j][1]-win[j][0]&&w[j][0]>=3n*D/100n&&a[j-1][1]<a[j][0],"strict convex material");}
req(eq(w[1],w[5])&&eq(w[2],w[4]),"plateau reflection");req(eq(w[2],[-newB[1],-newB[0]])&&eq(w[3],newD1),"binding and half gap");
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const f=x=>{const g=gcd(x,D);return String(x/g)+"/"+String(D/g)};
const d=x=>{let s=(x<0n?-x:x).toString().padStart(13,"0");return (x<0n?"-":"")+s.slice(0,-12)+"."+s.slice(-12)};
const rec=x=>({fraction:f(x),decimal:d(x)});
const obj=a=>Object.fromEntries(Object.entries(a).map(([k,v])=>[k,Array.isArray(v)?v.map(rec):rec(v)]));
return {E:obj(E),crossings:obj(a),cross_width:obj(Object.fromEntries(Object.entries(a).map(([k,v])=>[k,v[1]-v[0]]))),plateau_width:obj(w),guaranteed_windows:obj(win),extreme_guards:{N0_mu_lt:rec(a[0][0]),N6_mu_gt:rec(a[5][1])},oldB:oldB.map(rec),oldD1:oldD1.map(rec),oldD2:oldD2.map(rec),newB:newB.map(rec),newD1:newD1.map(rec),newD2:newD2.map(rec),old_binding_05_gate:"NONWIN preserved",gates:"PASS"};