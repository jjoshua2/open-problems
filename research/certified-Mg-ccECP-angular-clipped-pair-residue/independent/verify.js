// Independent Mg radial gates; alternating exp and polynomial-integrated hats.
const S=10n**40n,U=4000n,T=10n**12n,fl=(a,b)=>a/b-(a<0n&&a%b?1n:0n),ce=(a,b)=>-fl(-a,b),abs=x=>x<0n?-x:x;
const I=(a,b=1n)=>[fl(BigInt(a)*S,BigInt(b)),ce(BigInt(a)*S,BigInt(b))],A=(a,b)=>[a[0]+b[0],a[1]+b[1]],N=a=>[-a[1],-a[0]],D=(a,b)=>A(a,N(b)),M=(a,b)=>{let x=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((a,b)=>a<b?-1:a>b?1:0);return[fl(x[0],S),ce(x[3],S)]},sc=(a,n,d=1n)=>M(a,I(n,d)),div=(a,b)=>{if(b[0]<=0n)throw Error('division');return M(a,[fl(S*S,b[1]),ce(S*S,b[0])])},pow=(a,n)=>{let z=I(1);for(let i=0;i<n;i++)z=M(z,a);return z};
const dec=s=>{let n=s[0]==='-'?-1n:1n;if(n<0)s=s.slice(1);let [a,b='']=s.split('.');return I(n*BigInt(a+b),10n**BigInt(b.length))},sum=x=>x.reduce(A,I(0));
function expneg(x){if(x[0]<0n)throw Error('exp sign');if(x[0]>=120n*S)return[0n,1n];let y=x.slice(),k=0;while(y[1]>S/8n){y=[fl(y[0],2n),ce(y[1],2n)];k++}let term=I(1),s=I(1),lo;for(let j=1;j<=32;j++){term=sc(M(term,y),1,j);s=j%2?D(s,term):A(s,term);if(j===31)lo=s[0]}
let r=[lo,s[1]];for(let j=0;j<k;j++)r=[fl(r[0]*r[0],S),ce(r[1]*r[1],S)];return r}
const AA=dec('6.048538'),BB=dec('2.796989'),CC=dec('2.547408'),cb=dec('12.097075'),cc=dec('-17.108313'),corr=[[['5.936017','6.428631'],['1.592891','14.195491']],[['1.583969','3.315069'],['1.077297','4.403025']]].map(x=>x.map(([a,b])=>[dec(a),dec(b)]));
function grid(step,t=0){let nodes=[0];while(nodes.at(-1)<160000){let i=nodes.at(-1),h=i<16000?5:i<32000?10:i<64000?40:160;nodes.push(i+h*step)}if(t&&!nodes.includes(8000*t))throw Error('kink');
 function E(a,r){return expneg(M(a,pow(r,2)))}
 function point(i){let r=I(i,4000),e=[E(AA,r),E(BB,r),E(CC,r)],v=A(i?sc(div(D(e[0],I(1)),r),2):I(0),A(M(M(cb,r),e[1]),M(cc,e[2])));
 if(t)v=A(v,i>=8000*t?I(-1,t):D(I(1,t),sc(r,1,t*t)));
 let ex=corr.map(cs=>cs.map(([a,b])=>E(a,r))),ch=corr.map((cs,j)=>cs.reduce((v,[a,b],k)=>A(v,M(b,ex[j][k])),v));return{r,e,ex,ch:[...ch,v]}}
 function curv(a,b,y,ex){return M(M(b,ex),A(sc(a,2),sc(M(pow(a,2),pow(y,2)),4)))}
 let cells=[],left=point(nodes[0]);for(let i=1;i<nodes.length;i++){let right=point(nodes[i]),x=left.r,y=right.r,h=I(nodes[i]-nodes[i-1],4000);
 let f1=A(sc(M(pow(AA,2),y),3),sc(M(pow(AA,3),pow(y,3)),4,3)),f=f1;
 if(nodes[i-1]>0){let f2=A(M(A(sc(M(pow(AA,2),y),4),div(sc(AA,2),x)),left.e[0]),div(sc(D(I(1),right.e[0]),2),pow(x,3)));if(f2[1]<f1[1])f=f2}
 let loc=sum([sc(f,2),M(M(cb,left.e[1]),A(sc(M(pow(BB,2),pow(y,3)),4),sc(M(BB,y),6))),curv(CC,N(cc),y,left.e[2])]);
 let errors=corr.map((cs,j)=>cs.reduce((v,[a,b],k)=>A(v,curv(a,b,y,left.ex[j][k])),loc));errors.push(loc);
 let err=errors.map(e=>sc(M(e,pow(h,2)),1,8)[1]),lo=err.map((e,j)=>[left.ch[j][0]-e,right.ch[j][0]-e]),hi=err.map((e,j)=>[left.ch[j][1]+e,right.ch[j][1]+e]);
 cells.push({x:nodes[i-1],y:nodes[i],lo,hi});left=right}
 return{nodes,cells}
}
// Exact p endpoints in integer ticks, K=(9/(2h^2)+min p).
// Integrate polynomial p(t)-p(t)^2/K times hat product using generic monomial sum.
function polmul(a,b){let z=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]+=a[i]*b[j];return z}
function int60(a){return a.reduce((z,c,i)=>z+c*(60n/BigInt(i+1)),0n)}
function inertia(g,E,l){let n=g.cells.length,diag=Array.from({length:n},()=>[0n,0n]),off=[],minAbs=null,neg=0;
 for(let i=0;i<n;i++){let c=g.cells[i],h=BigInt(c.y-c.x),r=c.lo[l<2?l:2],ang=l?fl(BigInt(l*(l+1))*U*U*S,2n*BigInt(c.y)**2n):0n,p=r[0]+ang-BigInt(E)*S/1000000n,q=r[1]-r[0],mn=p<p+q?p:p+q;
 let Knum=9n*U*U*S+2n*h*h*mn,Kden=2n*h*h*S;if(Knum<=0n)throw Error('K');
 // p physical = (p+q t)/S, K physical=Knum/Kden.
 let u=[p*S*Knum,q*S*Knum,0n],v=polmul([p,q],[p,q]),w=u.map((a,j)=>a-v[j]*Kden),den=60n*U*S*S*Knum;
 function el(hats,sg){let mass=h*int60(polmul(w,hats)),num=mass*(2n*h)+BigInt(sg)*U*den,d=den*2n*h;return[fl(num*S,d),ce(num*S,d)]}
 let LL=el([1n,-2n,1n],1),LR=el([0n,1n,-1n],-1),RR=el([0n,0n,1n],1);
 if(i){diag[i-1]=A(diag[i-1],LL);off.push(LR)}diag[i]=A(diag[i],RR)
 }
 let p=diag[0];for(let i=0;i<n;i++){if(p[0]<=0n&&p[1]>=0n)throw Error('pivot straddle '+i);if(p[1]<0n)neg++;let v=p[0]>0n?p[0]:-p[1];if(minAbs===null||v<minAbs)minAbs=v;if(i+1===n)break;
 // interval square, reciprocal signed interval, direct endpoint division
 let [x,y]=off[i],lo=x<=0n&&y>=0n?0n:(x*x<y*y?x*x:y*y),hi=x*x>y*y?x*x:y*y,vals=[];
 for(let a of [lo,hi])for(let b of p){vals.push(b>0n?[fl(a,b),ce(a,b)]:[fl(-a,-b),ce(-a,-b)])}
 let qlo=vals.reduce((x,y)=>x<y[0]?x:y[0],vals[0][0]),qhi=vals.reduce((x,y)=>x>y[1]?x:y[1],vals[0][1]);p=[diag[i+1][0]-qhi,diag[i+1][1]-qlo]
 }return {n,negative:neg,minAbs:String(minAbs)}
}
function aux(q,prior,ref){let z0=grid(1,6),z={nodes:z0.nodes,cells:z0.cells.map(c=>({x:c.x,y:c.y,H:c.hi}))},T=10n**12n,qv=q.map(BigInt),fl=(x,y)=>x>=0n?x/y:-((-x+y-1n)/y),ce=(x,y)=>-fl(-x,y);if(qv.length!==6201||qv[0]||qv.at(-1)||qv.some(x=>x<0n))throw Error("q");
let N=0n,H=0n;for(let [i,c]of z.cells.entries()){let h=BigInt(c.y)-BigInt(c.x),x=qv[i],d=qv[i+1]-x,p=c.H[0][0],t=c.H[0][1]-p,poly=[x*x,2n*x*d,d*d];N+=h*poly.reduce((s,v,k)=>s+v*(6n/BigInt(k+1)),0n)/2n;let v=poly.reduce((s,y,k)=>s+y*(p*(12n/BigInt(k+1))+t*(12n/BigInt(k+2))),0n);H+=ce(U*d*d*S,2n*h)+ce(h*v,12n*U)}
let upper12=String(ce(H*3n*U*T,N*S));if(N.toString()!==ref.N||upper12!==ref.upper12)throw Error("aux");
let gates=[];for(let b of prior.fine.filter(x=>x.t===6))for(let p of b.g){let x=inertia(z0,p.x,p.l),y=inertia(z0,p.x+1,p.l);if(x.negative!==p.actual.negative||y.negative!==p.next.negative)throw Error("gate");gates.push({x:p.x,l:p.l,actual:x,next:y})}
return {N:String(N),H:String(H),upper12,gates}}
function remainderAlt(q,ref){const S=10n**12n,LC=25600n,U=4000n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;let qv=q.map(BigInt),nodes=[0n];while(nodes.at(-1)<160000n){let x=nodes.at(-1);nodes.push(x+(x<16000n?5n:x<32000n?10n:x<64000n?40n:160n))}
let mass=Array(160).fill(0n),N=0n;for(let i=0;i<nodes.length-1;i++){let x=nodes[i],y=nodes[i+1],h=y-x,a=qv[i],b=qv[i+1],d=b-a;N+=h*(a*a+a*b+b*b);for(let p=x;p<y;){let j=Number(p/1000n),e=min(y,BigInt(j+1)*1000n),u=a*h+d*(p-x),v=a*h+d*(e-x);if(LC%(h*h))throw Error("den");mass[j]+=(e-p)*(u*u+u*v+v*v)*(LC/(h*h));p=e}}
let total=mass.reduce((a,b)=>a+b,0n);if(total!==N*LC||mass.some((x,i)=>String(x)!==ref.mass[i]))throw Error("mass");
let caps=[S/10n,S/5n,2n*S/5n],A=[0n,0n,0n],R=[0n,0n,0n],f=mass.map((_,i)=>ce(max(-24n,24n-BigInt(i))*S,144n)),cnt=0;function isqrt(n){let a=0n,b=1n;while(b*b<=n)b*=2n;while(b-a>1n){let m=(a+b)/2n;if(m*m<=n)a=m;else b=m}return a}
for(let i=0;i<160;i++)for(let j=0;j<160;j++){let mi=BigInt(i),mj=BigInt(j),r=mi+1n,s=mj+1n,w=mass[i]*mass[j],rad=max(0n,4n*S/(r+s)-f[i]-f[j]);for(let k=0;k<3;k++)R[k]+=w*min(caps[k],rad)*16n;
for(let m=-8;m<8;m++){let c=BigInt(m),num=8n*(r*r+s*s)-2n*c*(m<0?r*s:mi*mj),Q=10n**8n,d2=ce(num*Q*Q,128n),d=isqrt(d2);if(d*d<d2)d++;let x=max(0n,S*Q/d-f[i]-f[j]);for(let k=0;k<3;k++)A[k]+=w*min(caps[k],x);cnt++}}
let den=16n*total*total;if(A.some((x,i)=>String(x)!==ref.A[i])||R.some((x,i)=>String(x)!==ref.R[i]))throw Error("cells");return JSON.parse(JSON.stringify({N,total,mass,cnt,caps,A,R,den,angular:A.map(x=>x/den),radial:R.map(x=>x/den)},(k,v)=>typeof v==="bigint"?String(v):v))}
