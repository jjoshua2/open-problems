// Independent Mg radial gates; alternating exp and polynomial-integrated hats.
const S=10n**40n,U=4000n,T=10n**12n,fl=(a,b)=>a/b-(a<0n&&a%b?1n:0n),ce=(a,b)=>-fl(-a,b),abs=x=>x<0n?-x:x;
const I=(a,b=1n)=>[fl(BigInt(a)*S,BigInt(b)),ce(BigInt(a)*S,BigInt(b))],A=(a,b)=>[a[0]+b[0],a[1]+b[1]],N=a=>[-a[1],-a[0]],D=(a,b)=>A(a,N(b)),M=(a,b)=>{let x=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((a,b)=>a<b?-1:a>b?1:0);return[fl(x[0],S),ce(x[3],S)]},sc=(a,n,d=1n)=>M(a,I(n,d)),div=(a,b)=>{if(b[0]<=0n)throw Error('division');return M(a,[fl(S*S,b[1]),ce(S*S,b[0])])},pow=(a,n)=>{let z=I(1);for(let i=0;i<n;i++)z=M(z,a);return z};
const dec=s=>{let n=s[0]==='-'?-1n:1n;if(n<0)s=s.slice(1);let [a,b='']=s.split('.');return I(n*BigInt(a+b),10n**BigInt(b.length))},sum=x=>x.reduce(A,I(0));
function expneg(x){if(x[0]<0n)throw Error('exp sign');if(x[0]>=120n*S)return[0n,1n];let y=x.slice(),k=0;while(y[1]>S/8n){y=[fl(y[0],2n),ce(y[1],2n)];k++}let term=I(1),s=I(1),lo;for(let j=1;j<=32;j++){term=sc(M(term,y),1,j);s=j%2?D(s,term):A(s,term);if(j===31)lo=s[0]}
let r=[lo,s[1]];for(let j=0;j<k;j++)r=[fl(r[0]*r[0],S),ce(r[1]*r[1],S)];return r}
const AA=dec('4.485378980'),BB=dec('2.242689490'),CC=dec('1.597104740'),cb=dec('8.970757960'),cc=dec('-7.721534080'),corr=[[['1.571886560','15.078480480']],[['1.427573570','12.378883830']]].map(x=>x.map(([a,b])=>[dec(a),dec(b)]));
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
function inertia(g,E,l,affine=false){let n=g.cells.length,diag=Array.from({length:n},()=>[0n,0n]),off=[],minAbs=null,neg=0;
 for(let i=0;i<n;i++){let c=g.cells[i],h=BigInt(c.y-c.x),r=c.lo[l<2?l:2],ang=l?fl(BigInt(l*(l+1))*U*U*S,2n*BigInt(c.y)**2n):0n,angL=affine&&l?fl(BigInt(l*(l+1))*U*U*S*(BigInt(c.y)+2n*h),2n*BigInt(c.y)**3n):ang,p=r[0]+angL-BigInt(E)*S/1000000n,q=r[1]-r[0]+ang-angL,mn=p<p+q?p:p+q;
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

function trial(g,q,l,affine){q=q.map(BigInt);if(q[0]||q.at(-1))throw Error('endpoint');let N=0n,H=0n;for(let [i,C]of g.cells.entries()){let a=q[i],b=q[i+1],h=BigInt(C.y-C.x),x=BigInt(C.x),y=BigInt(C.y),[v,w]=C.hi[l],n=h*(a*a+a*b+b*b);N+=n;H+=ce(U*(b-a)**2n*S,2n*h)+ce(h*(a*a*(3n*v+w)+2n*a*b*(v+w)+b*b*(v+3n*w)),12n*U);if(l){if(!i)H+=ce(b*b*U*S,h);else if(!affine)H+=ce(n*U*S,3n*x*x);else {let L=ce(U*U*S,x*x),R=ce(U*U*S,y*y);H+=ce(h*(L*(3n*a*a+2n*a*b+b*b)+R*(a*a+2n*a*b+3n*b*b)),12n*U)}}}return{N:String(N),H:String(H),u:String(ce(H*3n*U*T,N*S))}}
function replay(q,rows){let z=grid(1,7),out=rows.map(r=>({e:r.e,affine:r.affine,...inertia(z,r.e,1,r.affine)})),prior=[[0,-458466],[0,-257970],[2,-239673]].map(([l,e])=>({l,e,...inertia(z,e,l)}));return{out,prior,s:trial(z,q.s.q,0,false),pConstant:trial(z,q.p.q,1,false),pAffine:trial(z,q.p.q,1,true)}}
return (q1,q2)=>{let z=grid(1,7),gates=[-257970,-250000,-240000,-220000,-200000].map(e=>({e,...inertia(z,e,0)})),a=trial(z,q1,0,false),b=trial(z,q2,0,false),mix=0n;for(let [i,c]of z.cells.entries()){let h=BigInt(c.y-c.x),u=BigInt(q1[i]),v=BigInt(q1[i+1]),x=BigInt(q2[i]),y=BigInt(q2[i+1]);mix+=h*(2n*u*x+u*y+v*x+2n*v*y)}return {gates,a,b,mix:String(mix),nodes:z.nodes}};