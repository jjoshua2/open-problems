function replay(inputs){
const F=10n**50n,fl=(n,d)=>{if(d<0n)return fl(-n,-d);if(d===0n)throw Error("zero");return n>=0n?n/d:-((-n+d-1n)/d)},ce=(n,d)=>-fl(-n,d),rat=(n,d=1n)=>[fl(BigInt(n)*F,BigInt(d)),ce(BigInt(n)*F,BigInt(d))],plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>plus(a,neg(b)),mul=(a,b)=>{let z=a.flatMap(x=>b.map(y=>x*y)).sort((x,y)=>x<y?-1:x>y?1:0);return[fl(z[0],F),ce(z[3],F)]},div=(a,b)=>{if(b[0]<=0n)throw Error("den");return mul(a,[fl(F*F,b[1]),ce(F*F,b[0])])},sc=(a,n,d=1n)=>mul(a,rat(n,d)),sum=a=>a.reduce(plus,rat(0)),pow=(a,n)=>{let t=rat(1);for(let i=0;i<n;i++)t=mul(t,a);return t},Z=rat(0),O=rat(1);
function ePoint(t){if(t>=144n*F)return[0n,1n];let n=0;while(t>F/8n*(1n<<BigInt(n)))n++;let x=[fl(t,1n<<BigInt(n)),ce(t,1n<<BigInt(n))];let a=O,b=O,l=0n,h=0n;
for(let k=1;k<=70;k++){a=sc(mul(a,x),-1,k);b=plus(b,a);if(k===69)l=b[0];if(k===70)h=b[1]}let v=[l,h];while(n--)v=mul(v,v);return v;}
function eNeg(t){if(t[0]<0n)throw Error("negative");return[ePoint(t[1])[0],ePoint(t[0])[1]]}
const A=rat(535838717n,10n**8n),B=rat(367918975n,10n**8n),C=rat(160507673n,10n**8n),D=rat(-207764789n,10n**8n),G=rat(132389367n,10n**8n),J=rat(1069640234n,10n**8n);
let E0=rat(-182143766105n,10n**12n),pole=rat(-70224,10**6);
function node(t){let x=rat(t,16000),x2=mul(x,x),e=[A,B,C,G].map(a=>eNeg(mul(a,x2)));return{x,e,V:sum([t===0?Z:div(sub(e[0],O),x),mul(mul(A,x),e[1]),mul(D,e[2]),mul(J,e[3])])}}
function chord(l,r,h){let x=l.x,y=r.x,e=l.e,ye=r.e, y2=pow(y,2),y3=pow(y,3);
let f=plus(sc(mul(pow(A,2),y),3),sc(mul(pow(A,3),y3),4,3));if(x[0]>0n){let alt=plus(mul(plus(sc(mul(pow(A,2),y),4),div(sc(A,2),x)),e[0]),div(sc(sub(O,ye[0]),2),pow(x,3)));if(alt[1]<f[1])f=alt}
let d2=sum([f,mul(mul(A,plus(sc(mul(pow(B,2),y3),4),sc(mul(B,y),6))),e[1]),mul(mul(neg(D),plus(sc(mul(pow(C,2),y2),4),sc(C,2))),e[2]),mul(mul(J,plus(sc(mul(pow(G,2),y2),4),sc(G,2))),e[3])]);let pad=sc(mul(d2,pow(h,2)),1,8)[1],centers=[l.V,r.V].map(v=>fl(v[0]+v[1],2n));pad+= [l.V[1]-centers[0],centers[0]-l.V[0],r.V[1]-centers[1],centers[1]-r.V[0]].reduce((a,b)=>a>b?a:b,0n);
return {v:[[centers[0],centers[0]],[centers[1]-centers[0],centers[1]-centers[0]]],pad:[pad,pad]}}
const q=inputs.find(x=>x.step===1).q[0].map(a=>rat(BigInt(a),10n**12n));let grid=[0];for(let i=0;i<160000;){i+=i<16000?5:i<32000?10:i<64000?40:160;grid.push(i)}
if(grid.length!==6201||q.length!==grid.length||q[0][0]||q.at(-1)[1])throw Error("grid");
const hs=grid.slice(1).map((x,i)=>rat(x-grid[i],4000)),sl=hs.map((h,i)=>div(sub(q[i+1],q[i]),h));
const der=[sub(sl[0],mul(hs[0],div(sub(sl[1],sl[0]),plus(hs[0],hs[1]))))];
for(let i=1;i<q.length-1;i++)der.push(plus(sl[i-1],mul(hs[i-1],div(sub(sl[i],sl[i-1]),plus(hs[i],hs[i-1])))));der.push(Z);
const addp=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>plus(a[i]??Z,b[i]??Z)),conv=(a,b)=>{let c=Array(a.length+b.length-1).fill(Z);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=plus(c[i+j],mul(a[i],b[j]));return c},diff=a=>a.slice(1).map((v,i)=>sc(v,i+1)),scalar=(a,b)=>a.map(x=>mul(x,b)),inner=(a,b)=>sum(a.flatMap((x,i)=>b.map((y,j)=>sc(mul(x,y),1,i+j+1)))),evalp=(a,t)=>a.reduceRight((v,c)=>plus(c,mul(v,t)),Z);
function herm(y0,y1,v0,v1){return[y0,v0,sum([sc(y0,-3),sc(y1,3),sc(v0,-2),neg(v1)]),sum([sc(y0,2),sc(y1,-2),v0,v1])]}
function blank(){return{mass:Z,kin:Z,pot:Z,pad:Z,resid:Z,residPad:Z}}let cubic=blank(),hat=blank();
function collect(out,p,h,v,pad,res){let m=mul(h,inner(p,p)),dp=diff(p),kin=div(inner(dp,dp),sc(h,2)),pot=mul(h,inner(p,conv(v,p)));out.mass=plus(out.mass,m);out.kin=plus(out.kin,kin);out.pot=plus(out.pot,pot);out.pad=plus(out.pad,mul(m,pad));
if(res){let rr=addp(scalar(diff(dp),neg(div(rat(1,2),pow(h,2)))),conv(addp(v,[neg(E0)]),p));out.resid=plus(out.resid,mul(h,inner(rr,rr)));out.residPad=plus(out.residPad,mul(m,pow(pad,2)))}}
let left=node(0),subcells=0;
for(let k=0;k<hs.length;k++){let h=hs[k],hh=sc(h,1,4),p=herm(q[k],q[k+1],mul(h,der[k]),mul(h,der[k+1])),dp=diff(p),linear=[q[k],sub(q[k+1],q[k])];
for(let j=0;j<4;j++){let l=rat(j,4),r=rat(j+1,4),pc=herm(evalp(p,l),evalp(p,r),sc(evalp(dp,l),1,4),sc(evalp(dp,r),1,4)),ph=[evalp(linear,l),sc(linear[1],1,4)],right=node(4*grid[k]+(j+1)*(grid[k+1]-grid[k])),v=chord(left,right,hh);collect(cubic,pc,hh,v.v,v.pad,true);collect(hat,ph,hh,v.v,v.pad,false);left=right;subcells++}}
function bounds(a){let c=plus(a.kin,a.pot);return div([c[0]-a.pad[1],c[1]+a.pad[1]],a.mass)}
let E=bounds(cubic),Eh=bounds(hat),varb=div(sc(plus(cubic.resid,cubic.residPad),2),cubic.mass),gap=sub(pole,E),lower=sub(E,div(varb,gap))[0],U=E[1],tick=10n**35n,oldL=rat(-182145,10**6)[0],oldU=E0[1],width=U-lower;
return JSON.parse(JSON.stringify({scale:F,nodes:q.length,subcells,cubic,hat,cubicRayleigh:E,hatRayleigh:Eh,residualVarianceUpper:varb[1],denominatorLower:gap[0],selected:[lower,U],selectedFemtoHa:[fl(lower,tick),ce(U,tick)],hatFemtoUpper:ce(Eh[1],tick),widthUpperFemtoHa:ce(width,tick),lowerGainFemtoHa:fl(lower-oldL,tick),upperGainFemtoHa:fl(oldU-U,tick),primary:2n*width<=oldU-oldL||2n*(lower-oldL)>=oldU-oldL,secondary:oldU-U>=rat(1,10**7)[0]&&U<rat(-1821,10**4)[0]},(_,x)=>typeof x==="bigint"?String(x):x))
}