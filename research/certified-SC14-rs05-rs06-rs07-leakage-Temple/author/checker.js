function scPanel(Bprior){
const S=10n**24n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),root=n=>{if(n<0n)throw Error("sqrt");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}},sqrtLo=x=>root(x*S),sqrtUp=x=>{let n=x*S,z=root(n);return z*z===n?z:z+1n},mulLo=(a,b)=>fl(a*b,S),mulUp=(a,b)=>ce(a*b,S),min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b,dec=s=>{let neg=s.startsWith("-");if(neg)s=s.slice(1);let [a,b=""]=s.split(".");return BigInt(a+b)*10n**BigInt(24-b.length)*(neg?-1n:1n)};
const inputs=[{r:5,L:"47.015",U:"48.056135338744",Qg:"48.212395655209",Qc:"50.827859013302",targets:[["FCIQMC CBS","47.771616",".0003"],["VMC FermiNet16","47.777576",".00006"],["VMC SJB","47.782276",".00001"]]},{r:6,L:"29.46573",U:"31.042483647566",Qg:"31.047483647566",Qc:"32.736975570334",targets:[["VMC SJB calibration","31.05382378",".0022619548"]]},{r:7,L:"19.918654",U:"21.216503409012",Qg:"21.416503409012",Qc:"21.832971064816",targets:[["VMC SJB","21.21009184",".001781283"]]}],out=[];
let kl=326932919761n*10n**12n,ku=326932919762n*10n**12n,vl=40965153196n*10n**12n,vu=40965153197n*10n**12n,sl=-2556038366014n*10n**12n,su=-2556038366011n*10n**12n;
for(let row of inputs){let r=BigInt(row.r),L=dec(row.L),U=dec(row.U),Qg=dec(row.Qg),Qc=dec(row.Qc),hL=fl(12n*kl*400n,r*r)+fl((sl-ce(51n*vu,2n))*20n,r),hU=ce(12n*ku*400n,r*r)+ce((su-fl(51n*vl,2n))*20n,r),B=ce(Bprior,r*r),targets={};
let delta=hL-U,dep=fl(mulLo(delta,delta)*S,B+mulLo(delta,delta));if(Qc<=hU||U>=Qc)throw Error("pole");let p=fl((Qc-L)*S,Qc+hU-2n*L),P2=fl(mulLo(delta,delta)*p,B),op=fl(P2,3n);
let ground={hL,hU,B,dep,p,P2,op,mean:2n*dep};
for(let [label,Rs,se] of row.targets){let R=dec(Rs),SE=dec(se),g=Qc-R,gg=Qg-R,W=2n*SE,xmin=max(0n,R-U),xmax=R-L;
if(g<=0n||xmax<0n)throw Error("target");let tr={R,SE,g,gg,xmin,xmax,rows:[]};
for(let leak of ["0",".0001",".001"]){let ell=dec(leak),p0=S-ell;
 // f(x)=g*x - ell*(g+x)^2/4; numerator over 4*S^3, with x/g/ell in ticks.
 const F=x=>4n*S*g*x-ell*(g+x)**2n,den=4n*S*S; // F/den physical ticks
 if(2n*S*g<=ell*(g+xmax))throw Error("monotonic");
 let need=F(xmin)>0n?fl(F(xmin),den):0n,needStd=sqrtLo(need),threshold=F(W)>=0n?sqrtLo(fl(F(W),den)):null;
 for(let ss of [".01",".005",".002"]){let sig=dec(ss),sig2=mulUp(sig,sig),bound=sig2*den,lo=0n,hi=xmax,exhaust=F(hi)<=bound;
 if(!exhaust){while(hi-lo>1n){let m=(lo+hi)>>1n;if(F(m)>bound)hi=m;else lo=m}}
 let softL=R-hi,softWidth=min(R,U)-softL,impossible=softL>min(R,U),globalL=null,globalWidth=null;if(gg>0n){globalL=max(L,R-ce(sig2*S,gg));globalWidth=min(R,U)-globalL;}
 // projected conditional mean safe envelope and variance, no monotonicity needed
 let meanShift=sqrtUp(ce(sig2*ell,p0)),varProj=ce(sig2*S,p0),projL=null,projWidth=null;if(g>meanShift){projL=max(L,R-meanShift-ce(varProj*S,g-meanShift));projWidth=min(R,U)-projL;}
 let simpleL=max(L,R-ce((sig2+ce(ell*(Qc-L)**2n,4n*S*S))*S,g));
 tr.rows.push({leak,ss,need,needStd,threshold,softL,softWidth,impossible,globalL,globalWidth,projL,projWidth,simpleL,twice:!impossible&&globalWidth!==null&&globalWidth>=2n*softWidth,within2SE:!impossible&&softWidth<=W})
 }
}targets[label]=tr}
out.push({r:row.r,L,U,Qg,Qc,ground,targets})
}return JSON.parse(JSON.stringify(out,(k,v)=>typeof v==="bigint"?String(v):v))
}return scPanel;