
function mgPotential(step=1,t=4){
 const S=10n**30n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),I=(n,d=1n)=>[fl(BigInt(n)*S,BigInt(d)),ce(BigInt(n)*S,BigInt(d))],plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>plus(a,neg(b)),mul=(a,b)=>{let p=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((a,b)=>a<b?-1:a>b?1:0);return[fl(p[0],S),ce(p[3],S)]},div=(a,b)=>{if(b[0]<=0n)throw Error("den");return mul(a,[fl(S*S,b[1]),ce(S*S,b[0])])},sc=(a,n,d=1n)=>mul(a,I(n,d)),pow=(a,k)=>{let z=I(1);for(let j=0;j<k;j++)z=mul(z,a);return z},one=I(1),zero=I(0);
 function expNeg(x){if(x[0]<0n)throw Error("exp sign");if(x[0]>=120n*S)return[0n,1n];let y=x.slice(),h=0;while(y[1]>S/4n){y=[fl(y[0],2n),ce(y[1],2n)];h++}let t=one,z=one;for(let k=1;k<=24;k++){t=sc(mul(t,y),1,k);z=plus(z,t)}let next=sc(mul(t,y),1,25),tail=div(next,sub(one,sc(y,1,26)));let l=fl(S*S,z[1]+tail[1]),u=ce(S*S,z[0]);for(let k=0;k<h;k++){l=fl(l*l,S);u=ce(u*u,S)}return[l,u]}
 // Named Mg scalar STU: local ul zero, s,p,d Gaussian corrections.
 const channels=[[I(1732,1000),I(14676,1000)],[I(1115,1000),I(51757,10000)],[I(1203,1000),I(-1816,1000)]];
 let nodes=[0];while(nodes.at(-1)<160000){let x=nodes.at(-1),h=step*(x<16000?5:x<32000?10:x<64000?40:160);nodes.push(Math.min(160000,x+h))}
 if(t!==0&&(!Number.isSafeInteger(t)||t<=0||!nodes.includes(8000*t)))throw Error("kink");
 function node(i){let r=I(i,4000),r2=pow(r,2),ex=channels.map(([a,c])=>expNeg(mul(a,r2))),reserve=t===0?zero:i>=8000*t?I(-1,t):sub(I(1,t),sc(r,1,t*t)),vals=channels.map(([a,c],j)=>plus(mul(c,ex[j]),reserve));return {r,ex,vals};}
 let prev=node(0),cells=[];for(let j=1;j<nodes.length;j++){let next=node(nodes[j]),x=prev.r,y=next.r,h=I(nodes[j]-nodes[j-1],4000),mid=sc(plus(x,y),1,2);
  const err=channels.map(([a,c],i)=>{let ab=c[0]<0n?neg(c):c,curv=mul(ab,mul(plus(sc(mul(pow(a,2),pow(y,2)),4),sc(a,2)),prev.ex[i]));return sc(mul(curv,pow(h,2)),1,8)[1]});
  // -2/r concave: endpoint chord is a lower bound; midpoint tangent is upper.
  let clo=[0n,0n],chi=[0n,0n];if(nodes[j-1]>0){clo=[neg(div(I(2),x))[0],neg(div(I(2),y))[0]];let tang=r=>sub(div(sc(r,2),pow(mid,2)),div(I(4),mid));chi=[tang(x)[1],tang(y)[1]];}
  let lo=err.map((e,l)=>[prev.vals[l][0]-e+clo[0],next.vals[l][0]-e+clo[1]]),hi=err.map((e,l)=>[prev.vals[l][1]+e+chi[0],next.vals[l][1]+e+chi[1]]);
  cells.push({i0:nodes[j-1],i1:nodes[j],lo:lo[0],hi:hi[0],pLo:lo[1],pHi:hi[1],localLo:lo[2],err:err.map(String)});prev=next;
 }return{S:String(S),nodes,cells};
}
function barePotential(step=1){return mgPotential(step,0)}
function bInertia(z,E,l=0){
 let S=BigInt(z.S),U=4000n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),abs=x=>x>=0n?x:-x,lambda=BigInt(E),n=z.cells.length,diag=Array(n).fill(0n),diagHi=Array(n).fill(0n),offlo=[],offhi=[],minK=null;
 for(let [i,c]of z.cells.entries()){let h=BigInt(c.i1-c.i0),base=(l===0?c.lo:l===1?c.pLo:c.localLo).map(BigInt);if(l){let ang=fl(BigInt(l*(l+1))*U*U*S,2n*BigInt(c.i1)**2n);base=base.map(x=>x+ang)}let p=base[0]-lambda,q=base[1]-base[0],min=p<(p+q)?p:p+q,Knum=9n*S*U*(i===0?U-4n*h:U)+2n*h*h*min,Kden=2n*h*h*S;if(Knum<=0n)throw Error("Schur");if(minK===null)minK=[Knum,Kden];else if(Knum*minK[1]<minK[0]*Kden)minK=[Knum,Kden];
 let A=p*S*Knum-p*p*Kden,B=q*S*Knum-2n*p*q*Kden,C=-q*q*Kden,den=60n*U*S*S*Knum,combine=(a,b,c)=>h*(a*A+b*B+c*C),stiffDen=2n*h,stiffNum=i===0?U-4n*h:U;
 function el(a,b,c,sign){let mass=combine(a,b,c),nn=BigInt(sign)*stiffNum*den+mass*stiffDen,dd=stiffDen*den;return[fl(nn*S,dd),ce(nn*S,dd)]}
 let LL=el(20n,5n,2n,1),LR=el(10n,5n,3n,-1),RR=el(20n,15n,12n,1);if(i){diag[i-1]+=LL[0];diagHi[i-1]+=LL[1];offlo.push(LR[0]);offhi.push(LR[1])}diag[i]+=RR[0];diagHi[i]+=RR[1]}
 let p=[diag[0],diagHi[0]],minAbs=null,negative=0,checks=0,firstFail=-1;
 for(let i=0;i<n;i++){if(p[0]<=0n&&p[1]>=0n){firstFail=i;break}if(p[1]<0n)negative++;let a=p[0]>0n?p[0]:-p[1];if(minAbs===null||a<minAbs)minAbs=a;checks++;if(i+1===n)break;let u=offlo[i],v=offhi[i],sqlo=u<=0n&&v>=0n?0n:(u*u<v*v?u*u:v*v),sqhi=u*u>v*v?u*u:v*v;let X=[];for(let num of [sqlo,sqhi])for(let den of p)X.push(den>0n?[fl(num,den),ce(num,den)]:[fl(-num,-den),ce(-num,-den)]);let qlo=X.reduce((a,b)=>a<b[0]?a:b[0],X[0][0]),qhi=X.reduce((a,b)=>a>b[1]?a:b[1],X[0][1]);p=[diag[i+1]-qhi,diagHi[i+1]-qlo]}
 return{E:String(lambda),l,n,checks,minAbs:String(minAbs),firstFail,negative,pass:firstFail<0,minK:minK.map(String)}
}

const S=10n**30n,E=x=>BigInt(x)*10n**24n;
function thresholds(t,step,aPrior){
let z=mgPotential(step,t),tail=-S/20n-(S+BigInt(t)-1n)/BigInt(t)-18n;
function bound(l,k){let a=-2000000,b=Number(tail/10n**24n)-2;let gate=x=>bInertia(z,E(x),l);let lo=gate(a);if(!lo.pass||lo.negative>k)throw Error("bracket lo");let h=gate(b);if(h.pass&&h.negative<=k)return {x:b,l,k,next:null,actual:h,tailLimited:true};while(b-a>1){let m=Math.floor((a+b)/2),g=gate(m);if(g.pass&&g.negative<=k)a=m;else b=m}return{x:a,l,k,actual:gate(a),next:gate(a+1),tailLimited:false}}
const g=[bound(0,0),bound(0,1),bound(1,0),bound(2,0)],a=Math.min(g[0].x,g[2].x,g[3].x),c=Math.min(g[1].x,g[2].x,g[3].x);
return {t,step,a,c,pole:a+c,ground:2*a,tail:String(tail),g};
}
function bareBounds(step){let z=barePotential(step),g=[];for(let l of [0,1,2]){let a=-1000000,b=-50002;const gate=x=>bInertia(z,E(x),l);while(b-a>1){let m=Math.floor((a+b)/2),v=gate(m);if(v.pass&&v.negative===0)a=m;else b=m}g.push({x:a,l,actual:gate(a),next:gate(a+1)})}return{step,a:Math.min(...g.map(x=>x.x)),tail:String(-S/20n-18n),g};}
function oneUpper(z,q){let S=BigInt(z.S),U=4000n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b);q=q.map(BigInt);if(q.length!==z.nodes.length||q[0]||q.at(-1))throw Error("Dirichlet");let N=0n,H=0n;
 for(let [i,c]of z.cells.entries()){let h=BigInt(c.i1-c.i0),a=q[i],b=q[i+1],p=BigInt(c.hi[0]),r=BigInt(c.hi[1]),d=r-p;N+=h*(a*a+a*b+b*b);H+=ce(U*(b-a)**2n*S,2n*h)+ce(h*(a*a*(4n*p+d)+2n*a*b*(2n*p+d)+b*b*(4n*p+3n*d)),12n*U)-(i===0?S*b*b:0n)}
 // H upper in S units; norm exact N/(3U), q normalization cancellation.
 return{N:String(N),H:String(H),upper12:String(ce(H*3n*U*10n**12n,N*S)),upper:Number(H)*Number(3n*U)/Number(N*S)}}
function pairUpper(z,q){q=q.map(BigInt);let S=10n**30n,U=4000n,N=0n,raw=0n,ce=(a,b)=>(a+b-1n)/b;if(q.length!==z.nodes.length||q[0]||q.at(-1))throw Error("end");for(let i=0;i<z.cells.length;i++){let c=z.cells[i],h=BigInt(c.i1-c.i0),a=q[i],b=q[i+1],m=h*(a*a+a*b+b*b);if(i===0){raw+=ce(6n*U*h*b**4n*S,5n)}else{raw+=ce(U*m*(2n*N+m)*S,BigInt(c.i0))}N+=m}return {N:String(N),raw:String(raw),pairUpper12:String(ce(raw*10n**12n,S*N*N)),pair:Number(raw)/Number(S*N*N)}}
function totalUpper(z,q){let one=oneUpper(z,q),pair=pairUpper(z,q),N=BigInt(one.N),S=10n**30n,U=4000n,H=BigInt(one.H);if(one.N!==pair.N)throw Error("norm");let numerator=2n*H*3n*U*N+BigInt(pair.raw),den=N*N*S,ceil=(a,b)=>a>=0n?(a+b-1n)/b:a/b;return{one,pair,numerator:String(numerator),den:String(den),total12:String(ceil(numerator*10n**12n,den)),total:Number(numerator)/Number(den)}}function pairChord(z,q){q=q.map(BigInt);let S=10n**30n,U=4000n,N=0n,raw=0n,ce=(a,b)=>a>=0n?(a+b-1n)/b:a/b;if(q.length!==z.nodes.length||q[0]||q.at(-1))throw Error("end");for(let i=0;i<z.cells.length;i++){let c=z.cells[i],h=BigInt(c.i1-c.i0),a=q[i],b=q[i+1],d=b-a,m=h*(a*a+a*b+b*b);if(i===0){raw+=ce(6n*U*h*b**4n*S,5n)}else{let x=BigInt(c.i0),y=x+h,P=[N,3n*h*a*a,3n*h*a*d,h*d*d],p=[P[1],2n*P[2],3n*P[3]],coeff=Array(7).fill(0n);for(let j=0;j<P.length;j++)for(let k=0;k<p.length;k++){coeff[j+k]+=P[j]*p[k]*y;coeff[j+k+1]-=P[j]*p[k]*h}let v=coeff.reduce((z,b,k)=>z+b*(420n/BigInt(k+1)),0n);if(v<0n)throw Error("pair sign");raw+=ce(2n*U*v*S,420n*x*y)}N+=m}return{N:String(N),raw:String(raw),pairUpper12:String(ce(raw*10n**12n,S*N*N)),pair:Number(raw)/Number(S*N*N)}}
function chordTotal(z,q){let one=oneUpper(z,q),pair=pairChord(z,q),N=BigInt(one.N),S=10n**30n,U=4000n,H=BigInt(one.H);if(one.N!==pair.N)throw Error("norm");let numerator=2n*H*3n*U*N+BigInt(pair.raw),den=N*N*S,ceil=(a,b)=>a>=0n?(a+b-1n)/b:a/b;return{one,pair,numerator:String(numerator),den:String(den),total12:String(ceil(numerator*10n**12n,den)),total:Number(numerator)/Number(den)}}function angular(z,s,p){let S=10n**30n,U=4000n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),q=s.map(BigInt),v=p.map(BigInt),P={...z,cells:z.cells.map(c=>({...c,hi:c.pHi}))},hs=oneUpper(z,s),hp=oneUpper(P,p),cent=0n;
for(let i=0;i<z.cells.length;i++){let c=z.cells[i],h=BigInt(c.i1-c.i0),x=BigInt(c.i0),y=x+h,a=v[i],b=v[i+1];if(i===0)cent+=ce(S*b*b*U,h);else cent+=ce(S*h*U*((3n*a*a+2n*a*b+b*b)*y*y+(a*a+2n*a*b+3n*b*b)*x*x),12n*x*x*y*y)}
function multipole(a,b,l){let N=0n,L=0n,H=0n,loMoment=0n,hiMoment=0n,ell=BigInt(l);for(let i=0;i<z.cells.length;i++){let c=z.cells[i],h=BigInt(c.i1-c.i0),x=BigInt(c.i0),y=x+h,m=h*(2n*a[i]*b[i]+a[i]*b[i+1]+a[i+1]*b[i]+2n*a[i+1]*b[i+1]);if(m<0n)throw Error("mass");if(i===0){let num=72n*U*h*(a[1]*b[1])**2n*S,den=5n*(ell+3n);L+=fl(num,den);H+=ce(num,den)}else{L+=fl(U*(2n*m*loMoment+m*m*x**ell)*S,y**(ell+1n));H+=ce(U*(2n*m*hiMoment)*S,x**(ell+1n));H+=ce(U*m*m*S,x)}loMoment+=m*x**ell;hiMoment+=m*y**ell;N+=m}return{N:String(N),lo:String(L),hi:String(H)}}
let ss=pairChord(z,s),pp=pairChord(z,p),m1=multipole(q,v,1),m2=multipole(v,v,2),Ns=BigInt(hs.N),Np=BigInt(hp.N);if(BigInt(ss.N)!==Ns||BigInt(pp.N)!==Np||BigInt(m2.N)!==2n*Np)throw Error("norm");
let hssNum=2n*BigInt(hs.H)*3n*U*Ns+BigInt(ss.raw),hssDen=S*Ns*Ns,hppNum=(2n*(BigInt(hp.H)+cent)*3n*U*Np+BigInt(pp.raw))*20n+2n*BigInt(m2.hi),hppDen=60n*S*Np*Np,hspNum=BigInt(m1.lo),hspDen=12n*S*Ns*Np;
function total(e,d=1000000n){e=BigInt(e);if(e>0n)throw Error("negative mixing only");let num=(hssNum*hppDen*hspDen*d*d+2n*e*d*hspNum*hssDen*hppDen+e*e*hppNum*hssDen*hspDen)*3n,den=hssDen*hppDen*hspDen*(3n*d*d+e*e);return {e:String(e),d:String(d),num:String(num),den:String(den),upper12:String(ce(num*10n**12n,den)),approx:Number(ce(num*10n**12n,den))/1e12}}
return{hs,hp,cent:String(cent),ss,pp,m1,m2,hss:{num:String(hssNum),den:String(hssDen)},hpp:{num:String(hppNum),den:String(hppDen)},hsp:{num:String(hspNum),den:String(hspDen)},total}}
function transfer(p,U0t){
const T=10n**12n,S=10n**30n,U=4000n,ceil=(a,b)=>a>=0n?(a+b-1n)/b:a/b,floor=(a,b)=>-ceil(-a,b);
function root(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
const Ns=BigInt(p.hs.N),Np=BigInt(p.hp.N),s=BigInt(p.hs.upper12),pp=ceil((BigInt(p.hp.H)+BigInt(p.cent))*3n*U*T,Np*S);
const Jss=BigInt(p.ss.pairUpper12),Jpp=BigInt(p.pp.pairUpper12),x=Jss*Jpp,Jroot=root(x),direct=Jroot+(Jroot*Jroot<x?1n:0n);
if(direct*direct<x||((direct-1n)**2n)>=x)throw Error("root");
const dd=12n*S*Ns*Np;
if(dd!==BigInt(p.hsp.den)||p.hsp.num!==p.m1.lo)throw Error("exchange norm");
const exchLo=floor(BigInt(p.m1.lo)*T,dd),exchHi=ceil(BigInt(p.m1.hi)*T,dd);
const triplet=s+pp+direct-exchLo,singlet=s+pp+direct+exchHi,F2lo=floor(BigInt(p.m2.lo)*T,4n*S*Np*Np);
const tripletPP=2n*pp+Jpp-floor(F2lo,5n);
const ionL=-542176000000n,ionU=s,L0=-915104000000n,U0=BigInt(U0t),pole=-776398000000n;
if(!(triplet<ionL&&singlet<ionL&&U0+5000000000n<pole))throw Error("gates");
const out={s,p:pp,Jss,Jpp,direct,exchLo,exchHi,F2lo,triplet,singlet,tripletPP,ionL,ionU,groundL:L0,groundU:U0,pole,firstGapL:pole-U0,firstGapU:triplet-L0,tripletIonMargin:ionL-triplet,singletIonMargin:ionL-singlet,tripletPPIonMargin:ionL-tripletPP,verticalIonL:ionL-U0,verticalIonU:ionU-L0};
return Object.fromEntries(Object.entries(out).map(([k,v])=>[k,String(v)]))
}

function ppOnly(ar,ionL=-542176000000n){const S=10n**30n,T=10n**12n,U=4000n,ce=(a,b)=>a>=0n?(a+b-1n)/b:a/b,fl=(a,b)=>-ce(-a,b),Np=BigInt(ar.hp.N),p=ce((BigInt(ar.hp.H)+BigInt(ar.cent))*3n*U*T,Np*S),Jpp=BigInt(ar.pp.pairUpper12),F2lo=fl(BigInt(ar.m2.lo)*T,4n*S*Np*Np),tripletPP=2n*p+Jpp-fl(F2lo,5n);return Object.fromEntries(Object.entries({pUpper:p,Jpp,F2lo,tripletPP,margin:ionL-tripletPP}).map(([k,v])=>[k,String(v)]))}
function ppScan(z,q,p){let rows=[];for(let [mode,a,d] of [["expand",1,20],["expand",1,10],["expand",1,5],["expand",1,2],["contract",1,20],["contract",1,10],["contract",1,5],["contract",1,2]]){let p2=p.map((v,i)=>String(mode==="expand"?BigInt(v)*(BigInt(d*4000)+BigInt(a*z.nodes[i]))/BigInt(d*4000):BigInt(v)*BigInt(d*4000)/(BigInt(d*4000)+BigInt(a*z.nodes[i]))));let ar=angular(z,q,p2);rows.push({mode,a,d,...ppOnly(ar)})}return rows}
function main(qFile,ecpFile,srcFile){
const fs=require("fs"),crypto=require("crypto");function read(p,sha){let b=fs.readFileSync(p),g=crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex");if(g!==sha)throw Error("source "+p);return b.toString("utf8")}
let q=JSON.parse(read(qFile,"75c337f6a66645c07f813d7ca45132cf4dfcb94c")).q,ecp=read(ecpFile,"fca7b61d3b5876fd7e3b7f95aee7c6765ed2a157"),src=JSON.parse(read(srcFile,"fb2d51bd43d0813b9c10323f6a5abf28a9acf169"));
let section=ecp.slice(ecp.indexOf("Mg nelec"),ecp.indexOf("Al nelec",ecp.indexOf("Mg nelec"))).trim().split("\n").map(s=>s.trim().split(/\s+/).join(" ")).join("\n");if(section!=="Mg nelec 10\nMg ul\n2 1.000000000 0.000000000\nMg S\n2 1.732000000 14.676000000\nMg P\n2 1.115000000 5.175700000\nMg D\n2 1.203000000 -1.816000000")throw Error("ecp");
if(src.instance_id!=="Atom/Mg_q0_s0_none_stu"||src.params.Z!==12||src.params.core_electrons!==10||src.params.N_up!==1||src.params.N_dn!==1||src.params.basis!=="none"||!src.params.variant.includes("core-polarization term omitted"))throw Error("scope");
let coarse=[7,6,5,2,3,4,8].map(t=>thresholds(t,2)),fine=[6,7].map(t=>thresholds(t,1)),bare=bareBounds(2),z=barePotential(1),p=q.map((v,i)=>String(BigInt(v)*BigInt(z.nodes[i])/4000n));
if(q.length!==6201||q.some(v=>BigInt(v)<0n)||BigInt(q[0])||BigInt(q.at(-1)))throw Error("profile");let ar=angular(z,q,p),u=ar.total(-427300n);delete ar.total;
if(u.upper12!=="-800697122385"||fine[0].ground!==-915104||fine[1].pole!==-776398||bare.a!==-542176)throw Error("anchor");
let result=transfer(ar,u.upper12),ppGrid=ppScan(z,q,p),selected=ppGrid.reduce((a,b)=>BigInt(a.tripletPP)<BigInt(b.tripletPP)?a:b),gain=BigInt(result.tripletPP)-BigInt(selected.tripletPP);
if(BigInt(result.tripletPPIonMargin)>=0n||selected.mode!=="contract"||selected.d!==5||BigInt(selected.margin)<=0n||gain<1000000000n)throw Error("pp gates");
let oldN=388867662766832113453487373n,oldD=365927612748331070080000000n,delta=oldN*1000000n-915104n*oldD;if(delta*20n<oldD*1000000n)throw Error("gain");
return{coarse,fine,bare,ar,u,result,ppGrid,selected,ppGainTicks:String(gain),groundGainLower12:String(delta*10n**12n/(oldD*1000000n))}
}
if(typeof require!=="undefined")console.log(JSON.stringify(main(...process.argv.slice(2)),null,2));
