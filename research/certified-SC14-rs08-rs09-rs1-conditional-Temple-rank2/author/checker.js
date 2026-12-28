function panel(col){
const S=10n**24n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),root=n=>{if(n<0n)throw Error("sqrt");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}},sqrtL=x=>root(x*S),sqrtU=x=>{let n=x*S,z=root(n);return z*z===n?z:z+1n},mulL=(a,b)=>fl(a*b,S),mulU=(a,b)=>ce(a*b,S),dec=s=>{let neg=s.startsWith("-");if(neg)s=s.slice(1);let [a,b=""]=s.split(".");return BigInt(a+b)*10n**BigInt(24-b.length)*(neg?-1n:1n)};
const inp=[{r:8,L:"13.911646",U:"15.026373793293",Q:"15.076373793293",targets:[["VMC","14.99271382",".0010536302"]]},{r:9,L:"9.905392",U:"10.910705907407",Q:"10.915705907407",targets:[["VMC","10.85596092",".000791469"]]},{r:10,L:"7.105686",U:"8.058464342292",Q:"8.063464342292",targets:[["FCIQMC CBS","7.958976",".0004"],["VMC FermiNet16","7.96391",".0000196"]]}],out=[];
const kL=326932919761n*10n**12n,kU=326932919762n*10n**12n,vL=40965153196n*10n**12n,vU=40965153197n*10n**12n,selfL=-2556038366014n*10n**12n,selfU=-2556038366011n*10n**12n,VL=selfL-ce(51n*vU,2n),VU=selfU-fl(51n*vL,2n);
for(let row of inp){let a=BigInt(row.r),L=dec(row.L),U=dec(row.U),Q=dec(row.Q),hL=fl(12n*kL*400n,a*a)+fl(VL*20n,a),hU=ce(12n*kU*400n,a*a)+ce(VU*20n,a),delta=hL-U;
if(!(hL>Q&&Q>U&&delta>0n))throw Error("domain");let p=fl((Q-U)*S,Q+hU-2n*U),d2=mulL(delta,delta),ground={},targets={};
for(let R of [8,24]){let base=col["R"+R];for(let kind of ["signed","generic"]){let Bscaled=ce(BigInt(kind==="signed"?base.B:base.Bgeneric)*400n,a*a),prior24=ce(497030333916225n*10n**12n,a*a),B=R===24&&kind==="signed"&&prior24<Bscaled?prior24:Bscaled,dep=fl(d2*S,d2+B),P2=fl(d2*p,B),mean=2n*dep;
ground[R+"_"+kind]={B,Bscaled,p,dep,mean,P2,op:fl(P2,3n),higherCap:S-p-P2};
for(let [label,Rs,se]of row.targets){let E=dec(Rs),SE=dec(se),d=hL-E,ds=mulL(d,d),gap=Q-E;if(gap<=0n||E>U||E<L)throw Error("target");function test(p0){let g=(hL-L)*p0+(L-E)*S;return g>0n&&g*g>4n*B*S*p0*(S-p0)}let lo=S/2n,hi=S;if(test(lo)||!test(hi))throw Error("bracket");while(hi-lo>1n){let m=(lo+hi)>>1n;if(test(m))hi=m;else lo=m}
let tr={energyDep:S-hi,energyExcited:ce((E-L)*S,Q-L),sigma2SE:sqrtL(mulL(2n*SE,gap)),sigmaRows:{}};
for(let ss of [".01",".005",".002"]){let sig=dec(ss),sig2=mulU(sig,sig),D=sqrtU(B)+sig,D2=mulU(D,D),depV=fl(ds*S,ds+D2),temple=ce(sig2*S,gap),lower=E-temple>L?E-temple:L,width=E-lower,exc=ce(sig2*S,sig2+mulL(gap,gap)),ordinary=ce(sig2*S,mulL(gap,gap));tr.sigmaRows[ss]={depV,temple,lower,width,exc,ordinary,within2SE:width<=2n*SE,gain10:10n*width<=U-L};}
targets[label]??={};targets[label][R+"_"+kind]=tr;
}}}
out.push({r:row.r,L,U,Q,hL,hU,delta,p,ground,targets})
}return JSON.parse(JSON.stringify(out,(k,v)=>typeof v==="bigint"?String(v):v))}
return panel;