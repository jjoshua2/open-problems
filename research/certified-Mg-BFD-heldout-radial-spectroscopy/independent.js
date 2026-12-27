// Independent Mg radial gates; alternating exp and polynomial-integrated hats.
const S=10n**45n,U=4000n,T=10n**12n,fl=(a,b)=>a/b-(a<0n&&a%b?1n:0n),ce=(a,b)=>-fl(-a,b),abs=x=>x<0n?-x:x;
const I=(a,b=1n)=>[fl(BigInt(a)*S,BigInt(b)),ce(BigInt(a)*S,BigInt(b))],A=(a,b)=>[a[0]+b[0],a[1]+b[1]],N=a=>[-a[1],-a[0]],D=(a,b)=>A(a,N(b)),M=(a,b)=>{let x=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((a,b)=>a<b?-1:a>b?1:0);return[fl(x[0],S),ce(x[3],S)]},sc=(a,n,d=1n)=>M(a,I(n,d)),div=(a,b)=>{if(b[0]<=0n)throw Error('division');return M(a,[fl(S*S,b[1]),ce(S*S,b[0])])},pow=(a,n)=>{let z=I(1);for(let i=0;i<n;i++)z=M(z,a);return z};
const dec=s=>{let n=s[0]==='-'?-1n:1n;if(n<0)s=s.slice(1);let [a,b='']=s.split('.');return I(n*BigInt(a+b),10n**BigInt(b.length))},sum=x=>x.reduce(A,I(0));
function expneg(x){if(x[0]<0n)throw Error('exp sign');if(x[0]>=150n*S)return[0n,1n];let y=x.slice(),k=0;while(y[1]>S/4n){y=[fl(y[0],2n),ce(y[1],2n)];k++}let term=I(1),s=I(1),lo;for(let j=1;j<=40;j++){term=sc(M(term,y),1,j);s=j%2?D(s,term):A(s,term);if(j===39)lo=s[0]}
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
function replay(rows){let out=[];for(let row of [...rows.coarse,...rows.fine,rows.bare]){let t=row.t||0,g=grid(row.step,t),tail=-S/20n-(t?ce(S,BigInt(t)):0n)-18n*10n**15n,sub=[];for(let gate of row.g){let x=gate.x;if(BigInt(x)*S/1000000n>=tail||BigInt(x+1)*S/1000000n>=tail)throw Error('tail');let a=inertia(g,x,gate.l),b=inertia(g,x+1,gate.l);if(a.negative!==gate.actual.negative||b.negative!==gate.next.negative||a.n!==gate.actual.n||b.n!==gate.next.n)throw Error('rank mismatch');sub.push({l:gate.l,x,negative:a.negative,nextNegative:b.negative,minAbs:a.minAbs,nextMinAbs:b.minAbs,n:a.n})}
 out.push({t,step:row.step,gates:sub});}return out}function upperReplay(qRaw){
let g=grid(1,0),q=qRaw.map(BigInt),p=q.map((x,i)=>x*BigInt(g.nodes[i])/U);if(q.length!==6201||q.length!==g.nodes.length||q.some(x=>x<0n)||q[0]||q.at(-1))throw Error('profile');
function poly(a,b){return polmul(a,b)}
function integrate(a,den){return a.reduce((s,c,i)=>s+c*(den/BigInt(i+1)),0n)}
function orbital(q,l){let norm=0n,H=0n,cent=0n;
 for(let [i,c]of g.cells.entries()){let h=BigInt(c.y-c.x),x=BigInt(c.x),y=BigInt(c.y),a=q[i],d=q[i+1]-a,polyQ=poly([a,d],[a,d]),v=c.hi[l];
 norm+=h*integrate(polyQ,6n); // norm in units 6U
 H+=ce(U*d*d*S,2n*h)+ce(h*integrate(poly(polyQ,[v[0],v[1]-v[0]]),12n),12n*U);
 if(l){if(!x)cent+=ce(S*q[1]**2n*U,h);else cent+=ce(S*h*U*integrate(poly(polyQ,[y*y,x*x-y*y]),12n),12n*x*x*y*y)}
 }
 let hi=ce((H+cent)*6n*U*T,norm*S);return{norm,H,cent,hi}
}
function kernel(a,b,l,chord=false){let prefix=0n,loMoment=0n,hiMoment=0n,lo=0n,hi=0n;
 for(let [i,c]of g.cells.entries()){let h=BigInt(c.y-c.x),x=BigInt(c.x),y=BigInt(c.y),v=poly([a[i],a[i+1]-a[i]],[b[i],b[i+1]-b[i]]),der=v.map(t=>6n*h*t),cum=[prefix,...der.map((t,j)=>t/BigInt(j+1))],m=integrate(der,6n)/6n;
 if(m<0n||der.some((t,j)=>t%BigInt(j+1)!==0n))throw Error('mass');
 if(!x){let num=72n*U*h*(a[1]*b[1])**2n*S,den=5n*BigInt(l+3);lo+=fl(num,den);hi+=ce(num,den)}
 else{
 let L=BigInt(l);
 lo+=fl(U*(2n*m*loMoment+m*m*x**L)*S,y**(L+1n));
 if(chord){if(l!==0)throw Error('chord l');let polyV=poly(poly(cum,der),[y,-h]),integral=integrate(polyV,420n);hi+=ce(2n*U*S*integral,420n*x*y)}
 else{hi+=ce(2n*U*m*hiMoment*S,x**(L+1n))+ce(U*m*m*S,x)}
 }
 prefix+=m;loMoment+=m*x**BigInt(l);hiMoment+=m*y**BigInt(l);
 }return{norm:prefix,lo,hi}
}
let s=orbital(q,0),pp=orbital(p,1),ss=kernel(q,q,0,true),gg=kernel(p,p,0,true),cross=kernel(q,p,1),F2=kernel(p,p,2);if(ss.norm!==s.norm||gg.norm!==pp.norm||F2.norm!==pp.norm)throw Error('norm check');
let Jss=ce(ss.hi*T,S*s.norm**2n),Jpp=ce(gg.hi*T,S*pp.norm**2n),exLo=fl(cross.lo*T,3n*S*s.norm*pp.norm),exHi=ce(cross.hi*T,3n*S*s.norm*pp.norm),F2lo=fl(F2.lo*T,S*pp.norm**2n);
function isqrt(n){if(n<2n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let b=(a+n/a)/2n;if(b>=a)return a;a=b}}
let z=Jss*Jpp,direct=isqrt(z);if(direct*direct<z)direct++;if((direct-1n)**2n>=z||direct*direct<z)throw Error('sqrt');
let triplet=s.hi+pp.hi+direct-exLo,singlet=s.hi+pp.hi+direct+exHi,tripletPP=2n*pp.hi+Jpp-fl(F2lo,5n);
// Exact angular ground upper from rational normalized trial ss + e*cos gamma*pp.
let e=-427300n,d=1000000n;
const gcd=(a,b)=>{a=abs(a);while(b)[a,b]=[b,a%b];return a},rat=(a,b)=>{let g=gcd(a,b);return[a/g,b/g]},add=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),times=(a,b)=>rat(a[0]*b[0],a[1]*b[1]);
let hss=add(rat(12n*U*s.H,S*s.norm),rat(ss.hi,S*s.norm*s.norm)),hpp=add(add(rat(12n*U*(pp.H+pp.cent),3n*S*pp.norm),rat(gg.hi,3n*S*pp.norm*pp.norm)),rat(2n*F2.hi,15n*S*pp.norm*pp.norm)),hsp=rat(cross.lo,3n*S*s.norm*pp.norm);
let ray=times(add(add(times(hss,[d*d,1n]),times(hsp,[2n*e*d,1n])),times(hpp,[e*e,1n])),[3n,3n*d*d+e*e]),ground=ce(ray[0]*T,ray[1]);
return Object.fromEntries(Object.entries({s:s.hi,p:pp.hi,Jss,Jpp,direct,exchLo:exLo,exchHi:exHi,F2lo,triplet,singlet,tripletPP,groundU:ground}).map(([k,v])=>[k,String(v)]))
}


// Immutable author rows and q from manifest. All interval operations BigInt.
if(typeof require!=='undefined'){const fs=require('fs'),rows=JSON.parse(fs.readFileSync(process.argv[2],'utf8')),q=JSON.parse(fs.readFileSync(process.argv[3],'utf8')).q;console.log(JSON.stringify({gates:replay(rows),upper:upperReplay(q)},null,2))}
