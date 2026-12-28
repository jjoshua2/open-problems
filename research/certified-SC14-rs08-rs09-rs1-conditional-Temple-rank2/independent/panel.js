function audit(cols,ref){
const S=10n**24n,D=x=>{let [a,b='']=String(x).split('.');return BigInt(a+b)*10n**BigInt(24-b.length)},lo=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),hi=(a,b)=>-lo(-a,b),isqrt=n=>{let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(b-a>1n){let m=(a+b)/2n;if(m*m>n)b=m;else a=m}return a},upperRoot=n=>{let a=isqrt(n);return a*a===n?a:a+1n},min=(a,b)=>a<b?a:b;
let input=[["13.911646","15.026373793293","15.076373793293",{"VMC":["14.99271382",".0010536302"]}],["9.905392","10.910705907407","10.915705907407",{"VMC":["10.85596092",".000791469"]}],["7.105686","8.058464342292","8.063464342292",{"FCIQMC CBS":["7.958976",".0004"],"VMC FermiNet16":["7.96391",".0000196"]}]],out=[],nfields=0;
for(let j=0;j<3;j++){let r=j+8,a=BigInt(r),[L,U,Q]=input[j].slice(0,3).map(D),hL=lo(D(".326932919761")*4800n,a*a)+lo((2n*D("-2.556038366014")-51n*D(".040965153197"))*10n,a),hU=hi(D(".326932919762")*4800n,a*a)+hi((2n*D("-2.556038366011")-51n*D(".040965153196"))*10n,a);if(hL<=Q||Q<=U||U<=L)throw Error("guards");
let delta=hL-U,p=lo((Q-U)*S,Q+hU-2n*U),ground={},targets={},d2=lo(delta*delta,S);
for(let R of [8,24])for(let k of ["signed","generic"]){let label=R+"_"+k,Bscaled=hi(BigInt(cols[R][k==="signed"?"B":"Bgeneric"])*400n,a*a),B=R===24&&k==="signed"?min(Bscaled,hi(D("497.030333916225"),a*a)):Bscaled,dep=lo(d2*S,B+d2),P2=lo(d2*p,B);ground[label]={B,Bscaled,p,dep,mean:2n*dep,P2,op:P2/3n,higherCap:S-p-P2};
for(let [key,x] of Object.entries(input[j][3])){let [E,se]=x.map(D),gap=Q-E,d=hL-E,ds=lo(d*d,S);if(gap<=0n||E<L||E>U)throw Error("target");
let A=hL-L,C=(E-L)*S,aa=A*A+4n*B*S,bb=-2n*A*C-4n*B*S*S,cc=C*C,rad=bb*bb-4n*aa*cc;if(rad<0n)throw Error("quad");let cap=lo(-bb+isqrt(rad),2n*aa)+1n;
let exclude=z=>A*z>C&&(A*z-C)**2n>4n*B*S*z*(S-z);if(cap<=S/2n||cap>S||!exclude(cap)||exclude(cap-1n)||exclude(S/2n))throw Error("root");let tr={energyDep:S-cap,energyExcited:hi((E-L)*S,Q-L),sigma2SE:isqrt(lo(2n*se*gap,S)*S),sigmaRows:{}};
for(let sigstr of [".01",".005",".002"]){let sig=D(sigstr),sig2=hi(sig*sig,S),dU=upperRoot(B*S)+sig,dU2=hi(dU*dU,S),depV=lo(ds*S,ds+dU2),temple=hi(sig2*S,gap),lower=E-temple>L?E-temple:L,width=E-lower,gap2=lo(gap*gap,S),exc=hi(sig2*S,sig2+gap2),ordinary=hi(sig2*S,gap2);tr.sigmaRows[sigstr]={depV,temple,lower,width,exc,ordinary,within2SE:width<=2n*se,gain10:10n*width<=U-L}}
targets[key]??={};targets[key][label]=tr;
}}
out.push({r,L,U,Q,hL,hU,delta,p,ground,targets})}
out=JSON.parse(JSON.stringify(out,(k,v)=>typeof v==="bigint"?String(v):v));function cmp(a,b){if(a&&typeof a==="object"){if(Object.keys(a).length!==Object.keys(b).length)throw Error("shape");for(let k of Object.keys(a))cmp(a[k],b[k])}else{nfields++;if(a!==b)throw Error("field "+a+" "+b)}}cmp(out,ref);return {rows:out,nfields}
}