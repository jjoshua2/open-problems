function mgPotential(step=1,t=4){
 const S=10n**30n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),I=(n,d=1n)=>[fl(BigInt(n)*S,BigInt(d)),ce(BigInt(n)*S,BigInt(d))],plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>plus(a,neg(b)),mul=(a,b)=>{let p=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((a,b)=>a<b?-1:a>b?1:0);return[fl(p[0],S),ce(p[3],S)]},div=(a,b)=>{if(b[0]<=0n)throw Error("den");return mul(a,[fl(S*S,b[1]),ce(S*S,b[0])])},sc=(a,n,d=1n)=>mul(a,I(n,d)),pow=(a,k)=>{let z=I(1);for(let j=0;j<k;j++)z=mul(z,a);return z},one=I(1),zero=I(0);
 function expNeg(x){if(x[0]<0n)throw Error("exp sign");if(x[0]>=120n*S)return[0n,1n];let y=x.slice(),h=0;while(y[1]>S/4n){y=[fl(y[0],2n),ce(y[1],2n)];h++}let t=one,z=one;for(let k=1;k<=24;k++){t=sc(mul(t,y),1,k);z=plus(z,t)}let next=sc(mul(t,y),1,25),tail=div(next,sub(one,sc(y,1,26)));let l=fl(S*S,z[1]+tail[1]),u=ce(S*S,z[0]);for(let k=0;k<h;k++){l=fl(l*l,S);u=ce(u*u,S)}return[l,u]}
 // Named Mg scalar STU: local ul zero, s,p,d Gaussian corrections.
 const channels=[[I(2653,1000),I(13325,1000)],[I(3120,1000),I(-1574,1000)],[I(1),I(0)]];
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
function proposal(z,l,shift){let n=z.nodes.length-2,D=new Float64Array(n),O=new Float64Array(n-1),M=new Float64Array(n),P=new Float64Array(n-1);for(let i=0;i<z.cells.length;i++){let c=z.cells[i],h=(c.i1-c.i0)/4000,lo=l===0?c.lo:l===1?c.pLo:c.localLo,p=Number(lo[0])/1e30,r=Number(lo[1])/1e30,ang=l?l*(l+1)/2/((c.i0+c.i1)/8000)**2:0;p+=ang-shift;r+=ang-shift;let a=1/(2*h)+h*(3*p+r)/12,b=-1/(2*h)+h*(p+r)/12,d=1/(2*h)+h*(p+3*r)/12;if(i>0){D[i-1]+=a;M[i-1]+=h/3}if(i<n){D[i]+=d-(i===0?1:0);M[i]+=h/3}if(i>0&&i<n){O[i-1]=b;P[i-1]=h/6}}let L=D.slice();for(let i=1;i<n;i++)L[i]-=O[i-1]**2/L[i-1];let q=Float64Array.from({length:n},(_,i)=>{let r=z.nodes[i+1]/4000;return r**(l+1)*Math.exp(-r/3)});for(let j=0;j<20;j++){let h=Float64Array.from(q,(v,i)=>v*M[i]+(i?P[i-1]*q[i-1]:0)+(i<n-1?P[i]*q[i+1]:0));for(let i=1;i<n;i++)h[i]-=O[i-1]*h[i-1]/L[i-1];h[n-1]/=L[n-1];for(let i=n-2;i>=0;i--)h[i]=(h[i]-O[i]*h[i+1])/L[i];let m=Math.max(...h.map(Math.abs));q=h.map(x=>x/m)}return ["0",...Array.from(q,x=>String(Math.round(x*1e12))),"0"]}