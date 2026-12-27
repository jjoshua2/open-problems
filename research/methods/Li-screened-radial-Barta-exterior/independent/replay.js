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