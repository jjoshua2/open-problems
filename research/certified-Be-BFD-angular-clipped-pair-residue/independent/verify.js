function potential(step=1,t=4){
 const S=10n**35n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),I=(n,d=1n)=>[fl(BigInt(n)*S,BigInt(d)),ce(BigInt(n)*S,BigInt(d))],plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>plus(a,neg(b)),mul=(a,b)=>{let p=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((a,b)=>a<b?-1:a>b?1:0);return[fl(p[0],S),ce(p[3],S)]},div=(a,b)=>{if(b[0]<=0n)throw Error("den");return mul(a,[fl(S*S,b[1]),ce(S*S,b[0])])},sc=(a,n,d=1n)=>mul(a,I(n,d)),pow=(a,k)=>{let z=I(1);for(let j=0;j<k;j++)z=mul(z,a);return z},one=I(1),zero=I(0);
 function dec(s){let neg=s[0]==="-";if(neg)s=s.slice(1);let[a,b=""]=s.split(".");return I(BigInt(a+b)*(neg?-1n:1n),10n**BigInt(b.length))}
 function expNeg(x){if(x[0]<0n)throw Error("sign");if(x[0]>=120n*S)return[0n,1n];let y=x,h=0;while(y[1]>S/4n){y=[fl(y[0],2n),ce(y[1],2n)];h++}let p=one,z=one,upper;for(let k=1;k<=32;k++){p=sc(mul(p,y),1,k);z=k%2?sub(z,p):plus(z,p);if(k===31)upper=z[0]}let v=[upper,z[1]];for(let k=0;k<h;k++)v=mul(v,v);return v}
 let A=dec("4.586860010"),B=dec("2.293717780"),C=dec("2.104019640"),c=dec("9.173720030"),d=dec("-8.125991460"),F=dec("1"),g=dec("0"),channels=[[["2.717239880","14.904998100"]],[]].map(a=>a.map(([u,v])=>[dec(u),dec(v)]));
 // grid denominators 4000; step=1 is fine h=.00125/.0025/.01/.04. step=2 doubles.
 let nodes=[0];while(nodes.at(-1)<160000){let x=nodes.at(-1),h=step*(x<16000?5:x<32000?10:x<64000?40:160);nodes.push(Math.min(160000,x+h))}
 function node(i){let r=I(i,4000),sq=pow(r,2),ea=expNeg(mul(A,sq)),eb=expNeg(mul(B,sq)),ec=expNeg(mul(C,sq)),f=i?sc(div(sub(ea,one),r),2):zero,ef=expNeg(mul(F,sq)),reserve=t===0?zero:i>=8000*t?I(-1,t):sub(I(1,t),sc(r,1,t*t)),V=plus(plus(plus(plus(f,mul(c,mul(r,eb))),mul(d,ec)),mul(g,ef)),reserve);let ex=channels.map(ch=>ch.map(([u,v])=>expNeg(mul(u,sq)))),values=channels.map((ch,j)=>ch.reduce((z,[u,v],k)=>plus(z,mul(v,ex[j][k])),V));return{r,ea,eb,ec,ef,V,ex,values}}
 if(t!==0&&(!Number.isSafeInteger(t)||t<=0||!nodes.includes(8000*t)))throw Error("kink");let prev=node(nodes[0]),cells=[];for(let i=1;i<nodes.length;i++){let next=node(nodes[i]),x=prev.r,y=next.r,h=I(nodes[i]-nodes[i-1],4000);
 // absolute upper second derivative for canceled local f=(exp(-Ar²)-1)/r from integral representation or direct expression.
 let f1=plus(sc(mul(pow(A,2),y),3),sc(mul(pow(A,3),pow(y,3)),4,3)),f=f1;
 if(nodes[i-1]>0){let f2=plus(mul(plus(sc(mul(pow(A,2),y),4),div(sc(A,2),x)),prev.ea),div(sc(sub(one,next.ea),2),pow(x,3)));if(f2[1]<f1[1])f=f2}
 f=sc(f,2);let br=mul(c,mul(plus(sc(mul(pow(B,2),pow(y,3)),4),sc(mul(B,y),6)),prev.eb)),gaussC=mul(neg(d),mul(plus(sc(mul(pow(C,2),pow(y,2)),4),sc(C,2)),prev.ec)),gaussF=mul(neg(g),mul(plus(sc(mul(pow(F,2),pow(y,2)),4),sc(F,2)),prev.ef)),curv=plus(plus(plus(f,br),gaussC),gaussF),errLocal=sc(mul(curv,pow(h,2)),1,8)[1],errs=channels.map((ch,j)=>sc(mul(ch.reduce((z,[u,v],k)=>plus(z,mul(v,mul(plus(sc(mul(pow(u,2),pow(y,2)),4),sc(u,2)),prev.ex[j][k]))),curv),pow(h,2)),1,8)[1]),lo=errs.map((e,j)=>[prev.values[j][0]-e,next.values[j][0]-e]),hi=errs.map((e,j)=>[prev.values[j][1]+e,next.values[j][1]+e]);cells.push({i0:nodes[i-1],i1:nodes[i],lo:lo[0],hi:hi[0],pLo:lo[1],pHi:hi[1],localLo:[prev.V[0]-errLocal,next.V[0]-errLocal],err:errs.map(String)});prev=next}
 return {S:String(S),nodes,cells}}

function inertia(z,E,l){
let S=BigInt(z.S),U=4000n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),diag=Array(z.cells.length).fill(0n).map(()=>[0n,0n]),off=[],minK=Infinity;
let w=[7n,32n,12n,32n,7n];
for(let [i,c] of z.cells.entries()){
 let h=BigInt(c.i1-c.i0),v=(l===0?c.lo:l===1?c.pLo:c.localLo).map(BigInt),ang=fl(BigInt(l*(l+1))*U*U*S,2n*BigInt(c.i1)**2n),p=v.map(x=>x+ang-E),m=p[0]<p[1]?p[0]:p[1];
 // exact rational K=S units: 9U²S/(2h²)+m.
 let kd=2n*h*h,kn=9n*U*U*S+kd*m;if(kn<=0n)throw Error('K');minK=Math.min(minK,Number(kn)/Number(kd*S));
 // exact Boole quadrature on q(s)=p(s)-p(s)^2/K times hat products.
 let mass=[0n,0n,0n];for(let a=0n;a<=4n;a++){let P=(4n-a)*p[0]+a*p[1],Q=P*(4n*kn-P*kd);let f=w[Number(a)]*Q;mass[0]+=f*(4n-a)**2n;mass[1]+=f*(4n-a)*a;mass[2]+=f*a*a}
 let den=16n*16n*90n*U*kn;let entry=(j,sg)=>{let num=sg*U*S*den+2n*h*h*mass[j],d=2n*h*den;return[fl(num,d),ce(num,d)]};
 let LL=entry(0,1n),LR=entry(1,-1n),RR=entry(2,1n);
 if(i){diag[i-1]=diag[i-1].map((v,k)=>v+LL[k]);off.push(LR)}diag[i]=diag[i].map((v,k)=>v+RR[k]);
}
let p=diag[0],neg=0,minAbs=null;for(let i=0;i<diag.length;i++){if(p[0]<=0n&&p[1]>=0n)return{pass:false,i,neg};if(p[1]<0n)neg++;let a=p[0]>0n?p[0]:-p[1];if(minAbs===null||a<minAbs)minAbs=a;if(i===diag.length-1)break;
let o=off[i],x=o[0]**2n,y=o[1]**2n,lo=o[0]<=0n&&o[1]>=0n?0n:x<y?x:y,hi=x>y?x:y,vals=[];for(let n of [lo,hi])for(let d of p){if(d<0n)vals.push([fl(-n,-d),ce(-n,-d)]);else vals.push([fl(n,d),ce(n,d)])}
let qlo=vals.reduce((a,b)=>a<b[0]?a:b[0],vals[0][0]),qhi=vals.reduce((a,b)=>a>b[1]?a:b[1],vals[0][1]);p=[diag[i+1][0]-qhi,diag[i+1][1]-qlo]}
return{pass:true,n:diag.length,neg,minAbs:String(minAbs),minK}
}
function aux(q,prior,ref){let z0=potential(1,6),z={nodes:z0.nodes,cells:z0.cells.map(c=>({x:c.i0,y:c.i1,H:[c.hi]}))},S=BigInt(z0.S),U=4000n,T=10n**12n,qv=q.map(BigInt),fl=(x,y)=>x>=0n?x/y:-((-x+y-1n)/y),ce=(x,y)=>-fl(-x,y);if(qv.length!==6201||qv[0]||qv.at(-1)||qv.some(x=>x<0n))throw Error("q");
let N=0n,H=0n;for(let [i,c]of z.cells.entries()){let h=BigInt(c.y)-BigInt(c.x),x=qv[i],d=qv[i+1]-x,p=c.H[0][0],t=c.H[0][1]-p,poly=[x*x,2n*x*d,d*d];N+=h*poly.reduce((s,v,k)=>s+v*(6n/BigInt(k+1)),0n)/2n;let v=poly.reduce((s,y,k)=>s+y*(p*(12n/BigInt(k+1))+t*(12n/BigInt(k+2))),0n);H+=ce(U*d*d*S,2n*h)+ce(h*v,12n*U)}
let upper12=String(ce(H*3n*U*T,N*S));if(N.toString()!==ref.N||upper12!==ref.upper12)throw Error("aux");
let gates=[];for(let b of prior.bounds.filter(x=>x.t===6&&x.step===1))for(let p of b.g){let x=inertia(z0,BigInt(p.x)*S/1000000n,p.l),y=inertia(z0,BigInt(p.x+1)*S/1000000n,p.l);if(x.neg!==p.actual.negative||y.neg!==p.next.negative||!x.pass||!y.pass)throw Error("gate");gates.push({x:p.x,l:p.l,actual:x,next:y})}
return {N:String(N),H:String(H),upper12,gates}}
function remainderAlt(q,ref){const S=10n**12n,LC=25600n,U=4000n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;let qv=q.map(BigInt),nodes=[0n];while(nodes.at(-1)<160000n){let x=nodes.at(-1);nodes.push(x+(x<16000n?5n:x<32000n?10n:x<64000n?40n:160n))}
let mass=Array(160).fill(0n),N=0n;for(let i=0;i<nodes.length-1;i++){let x=nodes[i],y=nodes[i+1],h=y-x,a=qv[i],b=qv[i+1],d=b-a;N+=h*(a*a+a*b+b*b);for(let p=x;p<y;){let j=Number(p/1000n),e=min(y,BigInt(j+1)*1000n),u=a*h+d*(p-x),v=a*h+d*(e-x);if(LC%(h*h))throw Error("den");mass[j]+=(e-p)*(u*u+u*v+v*v)*(LC/(h*h));p=e}}
let total=mass.reduce((a,b)=>a+b,0n);if(total!==N*LC||mass.some((x,i)=>String(x)!==ref.mass[i]))throw Error("mass");
let caps=[S/10n,S/5n,2n*S/5n],A=[0n,0n,0n],R=[0n,0n,0n],f=mass.map((_,i)=>ce(max(-24n,24n-BigInt(i))*S,144n)),cnt=0;function isqrt(n){let a=0n,b=1n;while(b*b<=n)b*=2n;while(b-a>1n){let m=(a+b)/2n;if(m*m<=n)a=m;else b=m}return a}
for(let i=0;i<160;i++)for(let j=0;j<160;j++){let mi=BigInt(i),mj=BigInt(j),r=mi+1n,s=mj+1n,w=mass[i]*mass[j],rad=max(0n,4n*S/(r+s)-f[i]-f[j]);for(let k=0;k<3;k++)R[k]+=w*min(caps[k],rad)*16n;
for(let m=-8;m<8;m++){let c=BigInt(m),num=8n*(r*r+s*s)-2n*c*(m<0?r*s:mi*mj),Q=10n**8n,d2=ce(num*Q*Q,128n),d=isqrt(d2);if(d*d<d2)d++;let x=max(0n,S*Q/d-f[i]-f[j]);for(let k=0;k<3;k++)A[k]+=w*min(caps[k],x);cnt++}}
let den=16n*total*total;if(A.some((x,i)=>String(x)!==ref.A[i])||R.some((x,i)=>String(x)!==ref.R[i]))throw Error("cells");return JSON.parse(JSON.stringify({N,total,mass,cnt,caps,A,R,den,angular:A.map(x=>x/den),radial:R.map(x=>x/den)},(k,v)=>typeof v==="bigint"?String(v):v))}
