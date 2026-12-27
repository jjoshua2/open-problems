# Independent FULL PASS — third Li screened radial exterior Barta conditional reduction
Author blobs repository jjoshua2/open-problems README3690dbf940486f1a75f16438ed07997d625b436b, radial-exterior.js e0470e28e54d69704ad3f7639d2f776796d55240, rows42256a624516965d8cfc51cfdb8f665dd0870598. Original selective+IMS and refined compact proof audits separately frozen research/methods/Li-selective-shell-and-spatial-IMS-interior-reduction/independent/original-README.md and research/methods/Li-selective-shell-and-spatial-IMS-interior-reduction/independent/refined-README.md. Same actual official Li neutral 2up1down and LiH 2up2down R4.151, raw source live/pin Li4278cc8deebf82cfbdc8415c3415318c885e08eb and HLi906cd54b0b2bd4d18f0bb3c036781ede4e20d474 previously independently verified; exact LiH U−7.992682587325, H exact−.5 ⇒ strict Li lower prerequisite >−7.492682587325. Inherited exact Li+ full labeled-space lower−7.292776419183 from independently verified all-symmetry bare second pole + Temple proof. No actual ground lower/binding.
## Radial exterior form rigor
Same product cos/sin radial cutoffs: θ linear [R,R+w], B=R+w, fixed labeled assignments, all8 product squared partition unity and uniform IMS≤15/(4w²). All-in product retains original fixed 2up1down antisymmetry and zero-trace H¹_0 product-ball domain. Exactly one outside electron at r≥R (3 choices) retains its full kinetic and nuclear attraction, other two electrons have r_j≤B, repulsions from exterior≥2/(r+B) by triangle; keep *complete* ionic Hamiltonian of other two labels, apply full labeled-space Li+ lower for each exterior-coordinate slice (no same-spin exchange premise or dropped ionic terms). Remaining electron kinetic/exterior V lower independent of ionic variables by Fubini. Each exterior angular channel radial transform u=rψ gives radial kinetic −u''/2 on x=r−R>0 plus nonnegative l(l+1)/(2r²); exterior j_out identically zero r≤R ensures trace zero at R, cut off H¹, transformed radial channels H¹_0((0,∞)). Proof on compact smooth half-line functions and form-density with bounded V(r≥R) is sufficient: no hidden boundary terms or extension through origin, no s-wave approximation. For any positive smooth g on x>0 identity ∫(|u'|²/2+V|u|²)=∫g²|(u/g)'|²/2+∫(V−g''/(2g))|u|² by direct integration by parts for compact support (complex u allowed via real cross derivative). g~x or constant·x at boundary, no assertion it is eigenfunction, singular log derivative not an assumed boundary condition. Choosing V=−3/(x+R)+2/(x+R+B) and local potential≥−c implies all angular channels lower−c on actual exterior domain.
Two-out (3 choices): retain remaining one-body hydrogenic floor−9/2 and two exterior attractions−6/R; drop only nonnegative remaining kinetic/repulsion. All-out (1 choice) floor−9/R. Min over all assignments, then subtract uniform IMS once: full continuum lower≥min(L_int,L_ion−c,−9/2−6/R,−9/R)−15/(4w²), conditional on actual L_int in product-ball Dirichlet domain. No assumption exterior factors maintain antisymmetry; all label choices valid by full labeled lower. Both exterior and L_int gates must be strict to meet neutral threshold.
## Independent exact polynomial
For g=x exp(−a x), log derivative N/Q=(1−ax)/x. For g=x(x+b)^k exp(−a x), N/Q=[b+(1+k−ab)x−a x²]/[x(x+b)]. Independently construct g''/g=(N'Q−NQ'+N²)/Q² as polynomial rational algebra, constant numerator exactly zero (remove common x), no hand transcription of derivative terms. Positive remaining denominator D=x or x(x+b)² exactly. Multiply c+V−g''/(2g) by positive D(x+R)(x+R+B): P=(cD−numerator/2)(x+R)(x+R+B)−3D(x+R+B)+2D(x+R). All 13 author cubic/quintic coefficient lists exactly reproduced; k=9/4 rational powers harmless g positive C² on open half-line. Transform P by x=t/(1−t), Q(t)=(1−t)^nP(t/(1−t)), polynomial in t. Independently expand Q in ordinary monomial powers, for each archived interval [l,h] substitute t=l+(h−l)y via binomial expansion, convert degree-n power coefficients A_i to Bernstein b_j=Σ_{i≤j} A_i C(j,i)/C(n,i); not author's de Casteljau implementation. All archived leaf minimum coefficients exactly match incl every failed prefix, all10 passing covers exactly consecutive from0 to1, nonnegative (strict minima positive), all three failed terminal interval coeff lists exact. Positivity from Bernstein basis≥0, x≥0 maps to t∈[0,1). For failed cases evaluate exact rational P(x)<0 at x=143/50,93/50,31/25 (all values match), rejection of specific g,c only; numerical exterior arithmetic for a failed polynomial is hypothetical, not certified.
All13 exact exterior min floors, IMS, strict margin and required interior gate ticks reproduced. Positive cases: 6 cubic and4 quintic,3 negative scoped controls. At width20 quintic R6.5 B26.5 exterior−7.490151419183, strict margin .002531168142 and same interior gate >−7.483307587325, previous radius33 now26.5. At R6.5 width18 B24.5 margin≥.000332094067, interior >−7.481108513251. R7 width20 quintic B27 margin .015531168142 rescues corresponding scoped cubic failure. Nine-dimensional geometric volume ratio (26.5/33)^9≈.1388633 only, not compute speed claim. Prior R20/w9 obstruction scoped to different uniform rule remains valid (actual compact trial). Interior lower not solved, therefore no actual Li lower or neutral binding. No registry/public/VM work.
## Exact independent output
[
  {
    "R": "8/1",
    "w": "20/1",
    "B": "28/1",
    "a": "11/40",
    "c": "9/50",
    "k": "0/1",
    "coeff": [
      "396/5",
      "-779/20",
      "177/32",
      "91/640"
    ],
    "leaves": 4,
    "mins": [
      "29391/5120",
      "10221/40960",
      "25739/245760",
      "91/640"
    ],
    "completeCover": true,
    "negative": null,
    "extTick": [
      "-7482151419183",
      "-7482151419183"
    ],
    "marginTick": [
      "10531168142",
      "10531168142"
    ],
    "interiorGateTick": [
      "-7483307587325",
      "-7483307587325"
    ],
    "passExterior": true
  },
  {
    "R": "15/2",
    "w": "18/1",
    "B": "51/2",
    "a": "57/200",
    "c": "9/50",
    "k": "0/1",
    "coeff": [
      "5643/80",
      "-1214691/32000",
      "788831/160000",
      "11151/80000"
    ],
    "leaves": 5,
    "mins": [
      "3011839/640000",
      "191817/2560000",
      "164673/5120000",
      "2691411/40960000",
      "11151/80000"
    ],
    "completeCover": true,
    "negative": null,
    "extTick": [
      "-7484350493258",
      "-7484350493257"
    ],
    "marginTick": [
      "8332094067",
      "8332094068"
    ],
    "interiorGateTick": [
      "-7481108513251",
      "-7481108513250"
    ],
    "passExterior": true
  },
  {
    "R": "15/2",
    "w": "20/1",
    "B": "55/2",
    "a": "57/200",
    "c": "37/200",
    "k": "0/1",
    "coeff": [
      "1197/16",
      "-255909/6400",
      "173487/32000",
      "11551/80000"
    ],
    "leaves": 4,
    "mins": [
      "1615703/320000",
      "603747/5120000",
      "224173/10240000",
      "11551/80000"
    ],
    "completeCover": true,
    "negative": null,
    "extTick": [
      "-7487151419183",
      "-7487151419183"
    ],
    "marginTick": [
      "5531168142",
      "5531168142"
    ],
    "interiorGateTick": [
      "-7483307587325",
      "-7483307587325"
    ],
    "passExterior": true
  },
  {
    "R": "15/2",
    "w": "24/1",
    "B": "63/2",
    "a": "29/100",
    "c": "19/100",
    "k": "0/1",
    "coeff": [
      "3393/40",
      "-361917/8000",
      "246787/40000",
      "2959/20000"
    ],
    "leaves": 4,
    "mins": [
      "45903/8000",
      "172557/1280000",
      "59839/2560000",
      "2959/20000"
    ],
    "completeCover": true,
    "negative": null,
    "extTick": [
      "-7489286835850",
      "-7489286835849"
    ],
    "marginTick": [
      "3395751475",
      "3395751476"
    ],
    "interiorGateTick": [
      "-7486172170659",
      "-7486172170658"
    ],
    "passExterior": true
  },
  {
    "R": "8/1",
    "w": "32/1",
    "B": "40/1",
    "a": "7/25",
    "c": "37/200",
    "k": "0/1",
    "coeff": [
      "2688/25",
      "-35208/625",
      "4653/625",
      "729/5000"
    ],
    "leaves": 5,
    "mins": [
      "293889/40000",
      "47307/320000",
      "350187/5120000",
      "2034693/20480000",
      "729/5000"
    ],
    "completeCover": true,
    "negative": null,
    "extTick": [
      "-7481438528558",
      "-7481438528558"
    ],
    "marginTick": [
      "11244058767",
      "11244058767"
    ],
    "interiorGateTick": [
      "-7489020477950",
      "-7489020477950"
    ],
    "passExterior": true
  },
  {
    "R": "8/1",
    "w": "40/1",
    "B": "48/1",
    "a": "7/25",
    "c": "19/100",
    "k": "0/1",
    "coeff": [
      "3136/25",
      "-41576/625",
      "5582/625",
      "377/2500"
    ],
    "leaves": 5,
    "mins": [
      "170001/20000",
      "25819/160000",
      "143743/1920000",
      "1158197/10240000",
      "377/2500"
    ],
    "completeCover": true,
    "negative": null,
    "extTick": [
      "-7485120169183",
      "-7485120169183"
    ],
    "marginTick": [
      "7562418142",
      "7562418142"
    ],
    "interiorGateTick": [
      "-7490338837325",
      "-7490338837325"
    ],
    "passExterior": true
  },
  {
    "R": "7/1",
    "w": "20/1",
    "B": "27/1",
    "a": "3/10",
    "c": "19/100",
    "k": "0/1",
    "coeff": [
      "357/5",
      "-4119/100",
      "1049/200",
      "29/200"
    ],
    "leaves": 13,
    "mins": [
      "89/20",
      "1943/2048",
      "96397/409600",
      "204929/3276800",
      "13297/1048576",
      "5984643/1677721600",
      "31923743/21474836480",
      "81693633/171798691840",
      "2482581463/10995116277760",
      "1783465149/17592186044416",
      "138225445841/3518437208883200",
      "46546170837/5629499534213120",
      "930927990787/1801439850948198400"
    ],
    "completeCover": false,
    "negative": {
      "x": "143/50",
      "poly": "-2732947/25000000"
    },
    "extTick": [
      "-7492151419183",
      "-7492151419183"
    ],
    "marginTick": [
      "531168142",
      "531168142"
    ],
    "interiorGateTick": [
      "-7483307587325",
      "-7483307587325"
    ],
    "passExterior": false
  },
  {
    "R": "6/1",
    "w": "20/1",
    "B": "26/1",
    "a": "13/40",
    "c": "1/5",
    "k": "0/1",
    "coeff": [
      "312/5",
      "-4339/100",
      "7869/1600",
      "471/3200"
    ],
    "leaves": 6,
    "mins": [
      "77041/25600",
      "15297/65536",
      "58972373/838860800",
      "7132767/6710886400",
      "76819500861/1759218604441600",
      "682963013819613/57646075230342348800"
    ],
    "completeCover": false,
    "negative": {
      "x": "93/50",
      "poly": "-137409753/400000000"
    },
    "extTick": [
      "-7502151419183",
      "-7502151419183"
    ],
    "marginTick": [
      "-9468831858",
      "-9468831858"
    ],
    "interiorGateTick": [
      "-7483307587325",
      "-7483307587325"
    ],
    "passExterior": false
  },
  {
    "R": "13/2",
    "w": "20/1",
    "B": "53/2",
    "a": "23/40",
    "c": "47/250",
    "k": "9/4",
    "coeff": [
      "429/10",
      "177883/8000",
      "-31969/4000",
      "-53341/32000",
      "12457/6400",
      "363/16000"
    ],
    "leaves": 3,
    "mins": [
      "7353/4096",
      "1246731/8192000",
      "363/16000"
    ],
    "completeCover": true,
    "negative": null,
    "extTick": [
      "-7490151419183",
      "-7490151419183"
    ],
    "marginTick": [
      "2531168142",
      "2531168142"
    ],
    "interiorGateTick": [
      "-7483307587325",
      "-7483307587325"
    ],
    "passExterior": true
  },
  {
    "R": "7/1",
    "w": "20/1",
    "B": "27/1",
    "a": "23/40",
    "c": "7/40",
    "k": "9/4",
    "coeff": [
      "238/5",
      "37341/400",
      "101/160",
      "-12199/1600",
      "4299/3200",
      "31/3200"
    ],
    "leaves": 3,
    "mins": [
      "2165/512",
      "76369/327680",
      "31/3200"
    ],
    "completeCover": true,
    "negative": null,
    "extTick": [
      "-7477151419183",
      "-7477151419183"
    ],
    "marginTick": [
      "15531168142",
      "15531168142"
    ],
    "interiorGateTick": [
      "-7483307587325",
      "-7483307587325"
    ],
    "passExterior": true
  },
  {
    "R": "6/1",
    "w": "20/1",
    "B": "26/1",
    "a": "3/5",
    "c": "19/100",
    "k": "9/4",
    "coeff": [
      "576/5",
      "-852/25",
      "-17159/400",
      "-4989/800",
      "141/100",
      "1/100"
    ],
    "leaves": 9,
    "mins": [
      "1069/1024",
      "8956569601/26843545600",
      "2388198683/34359738368",
      "10415878370253/879609302220800",
      "5600160795034273/1152921504606846976",
      "1276281024847389459/922337203685477580800",
      "19541492356757988245/37778931862957161709568",
      "509577120781284587391/6044629098073145873530880",
      "29905026720755224411051241/990352031428304219919299379200"
    ],
    "completeCover": false,
    "negative": {
      "x": "31/25",
      "poly": "-12075955217/7812500000"
    },
    "extTick": [
      "-7492151419183",
      "-7492151419183"
    ],
    "marginTick": [
      "531168142",
      "531168142"
    ],
    "interiorGateTick": [
      "-7483307587325",
      "-7483307587325"
    ],
    "passExterior": false
  },
  {
    "R": "7/1",
    "w": "24/1",
    "B": "31/1",
    "a": "23/40",
    "c": "9/50",
    "k": "9/4",
    "coeff": [
      "266/5",
      "39639/400",
      "-1231/800",
      "-13373/1600",
      "5271/3200",
      "47/3200"
    ],
    "leaves": 3,
    "mins": [
      "2305/512",
      "79349/327680",
      "47/3200"
    ],
    "completeCover": true,
    "negative": null,
    "extTick": [
      "-7479286835850",
      "-7479286835849"
    ],
    "marginTick": [
      "13395751475",
      "13395751476"
    ],
    "interiorGateTick": [
      "-7486172170659",
      "-7486172170658"
    ],
    "passExterior": true
  },
  {
    "R": "13/2",
    "w": "18/1",
    "B": "49/2",
    "a": "23/40",
    "c": "47/250",
    "k": "9/4",
    "coeff": [
      "403/10",
      "268581/8000",
      "391/1000",
      "-399/6400",
      "60833/32000",
      "363/16000"
    ],
    "leaves": 2,
    "mins": [
      "609/256",
      "363/16000"
    ],
    "completeCover": true,
    "negative": null,
    "extTick": [
      "-7492350493258",
      "-7492350493257"
    ],
    "marginTick": [
      "332094067",
      "332094068"
    ],
    "interiorGateTick": [
      "-7481108513251",
      "-7481108513250"
    ],
    "passExterior": true
  }
]
## Independent reproducible verifier
Use pinned author rows blob and invoke radialAudit(rows); no author code needed. All executed hosted JS.
```js
function radialAudit(rows){
const gcd=(a,b)=>{a=a<0n?-a:a;while(b){let c=a%b;a=b;b=c}return a},q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error("den");let g=gcd(a,b);return[a/g,b/g]},P=s=>q(...s.split("/")),A=(x,y)=>q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),S=(x,y)=>A(x,[-y[0],y[1]]),M=(x,y)=>q(x[0]*y[0],x[1]*y[1]),D=(x,y)=>q(x[0]*y[1],x[1]*y[0]),str=x=>x.join("/"),pow=(a,n)=>q(a[0]**BigInt(n),a[1]**BigInt(n)),sum=a=>a.reduce(A,q(0)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],min=a=>a.reduce((x,y)=>cmp(x,y)<0n?x:y),F=(a,b)=>a/b-(a<0n&&a%b?1n:0n),C=(a,b)=>-F(-a,b),tick=x=>[F(x[0]*10n**12n,x[1]),C(x[0]*10n**12n,x[1])].map(String),z=q(0),one=q(1);
const fac=[1n];for(let j=1;j<=8;j++)fac[j]=fac[j-1]*BigInt(j);const bin=(n,k)=>fac[n]/(fac[k]*fac[n-k]);
function pm(a,b){let r=Array(a.length+b.length-1).fill(z);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)r[i+j]=A(r[i+j],M(a[i],b[j]));return r}
const sm=(a,v)=>a.map(x=>M(x,v)),pa=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>A(a[i]||z,b[i]||z)),ps=(a,b)=>pa(a,sm(b,q(-1))),der=a=>a.slice(1).map((v,i)=>M(v,q(i+1)));
function derive(row){let R=P(row.R),B=P(row.B),W=P(row.w),a=P(row.a),c=P(row.c),k=row.k?P(row.k):null,b=row.b?P(row.b):null;if(R[0]<=0n||a[0]<=0n||W[0]<=0n||cmp(B,A(R,W)))throw Error("geometry");
 let num,den; // logarithmic derivative g'/g=N/Q, g''/g=(N'Q−NQ'+N²)/Q²; divide zero constant x factor
 let Q=k?[z,b,one]:[z,one],N=k?[b,S(A(one,k),M(a,b)),M(a,q(-1))]:[one,M(a,q(-1))];
 let raw=pa(ps(pm(der(N),Q),pm(N,der(Q))),pm(N,N));
 if(raw[0][0]!==0n)throw Error("pole cancellation");num=raw.slice(1);den=pm(Q,Q).slice(1);
 let xR=[R,one],xF=[A(R,B),one],p=pa(pa(pm(ps(sm(den,c),sm(num,q(1,2))),pm(xR,xF)),sm(pm(den,xF),q(-3))),sm(pm(den,xR),q(2)));
 if(JSON.stringify(p.map(str))!==JSON.stringify(row.coeff))throw Error("polynomial mismatch");
 return p;
}
function tPower(p){let n=p.length-1,y=Array(n+1).fill(z);for(let i=0;i<=n;i++)for(let j=0;j<=n-i;j++)y[i+j]=A(y[i+j],M(p[i],q((j%2?-1n:1n)*bin(n-i,j))));return y;}
function restrictedPower(a,l,h){let n=a.length-1,d=S(h,l),b=Array(n+1).fill(z);for(let i=0;i<=n;i++)for(let j=0;j<=i;j++)b[j]=A(b[j],M(a[i],M(q(bin(i,j)),M(pow(l,i-j),pow(d,j)))));return b;}
function bernPower(a){let n=a.length-1,b=[];for(let j=0;j<=n;j++){let v=z;for(let i=0;i<=j;i++)v=A(v,M(a[i],q(bin(j,i),bin(n,i))));b.push(v)}return b;}
let L=q(-7292776419183n,10n**12n),target=q(-7492682587325n,10n**12n),checks=[];
for(let row of [...rows.linear,...rows.power]){
 let p=derive(row),t=tPower(p),last=z,numLeaves=0,mins=[];
 for(let leaf of row.proof.leaves){let lo=P(leaf.lo),hi=P(leaf.hi),b=bernPower(restrictedPower(t,lo,hi)),m=min(b);if(cmp(last,lo)||cmp(lo,hi)>=0n||str(m)!==leaf.min||m[0]<0n)throw Error("leaf");last=hi;numLeaves++;mins.push(str(m));}
 if(row.proof.pass&&cmp(last,one))throw Error("cover");
 if(!row.proof.pass){let neg=row.proof.neg,lo=P(neg.lo),hi=P(neg.hi),b=bernPower(restrictedPower(t,lo,hi));if(str(lo)!==str(last)||JSON.stringify(b.map(str))!==JSON.stringify(neg.coeff))throw Error("negative terminal");let x=P(row.negative.x),val=p.reduceRight((a,b)=>A(b,M(x,a)),z);if(x[0]<0n||val[0]>=0n||str(val)!==row.negative.poly)throw Error("negative eval");}
 let R=P(row.R),w=P(row.w),c=P(row.c),loss=D(q(15,4),pow(w,2)),floors=[S(L,c),S(q(-9,2),D(q(6),R)),D(q(-9),R)],ext=S(min(floors),loss),margin=S(ext,target),gate=A(target,loss),pass=row.proof.pass&&margin[0]>0n;
 if(JSON.stringify([tick(ext),tick(margin),tick(gate),pass])!==JSON.stringify([row.extTick,row.marginTick,row.interiorGateTick,row.passExterior]))throw Error("gate");
 checks.push({R:row.R,w:row.w,B:row.B,a:row.a,c:row.c,k:row.k??"0/1",coeff:p.map(str),leaves:numLeaves,mins,completeCover:row.proof.pass,negative:row.negative,extTick:tick(ext),marginTick:tick(margin),interiorGateTick:tick(gate),passExterior:pass});
}
return checks
}
```
