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
function newRad(tr){let z=grid(1,7),rows=[];for(let [l,e]of [[0,-460947],[0,-460946],[0,-258112],[0,-258111],[1,-318336],[1,-318335],[2,-239666],[2,-239665],[1,-250000],[1,-240000],[1,-230000]])rows.push({l,e,...inertia(z,e,l)});function trial(q,l){q=q.map(BigInt);if(q[0]||q.at(-1))throw Error('end');let N=0n,H=0n;for(let [i,C]of z.cells.entries()){let a=q[i],b=q[i+1],h=BigInt(C.y-C.x),x=BigInt(C.x),[v,w]=C.hi[l],n=h*(a*a+a*b+b*b);N+=n;H+=ce(U*(b-a)**2n*S,2n*h)+ce(h*(a*a*(3n*v+w)+2n*a*b*(v+w)+b*b*(v+3n*w)),12n*U);if(l)H+=i===0?ce(b*b*U*S,h):ce(n*U*S,3n*x*x)}return{N:String(N),H:String(H),u:String(ce(H*3n*U*T,N*S))}}return{rows,s:trial(tr.s.q,0),p:trial(tr.p.q,1)}}
function histAlternate(z,s,p){const LC=25600n,S=10n**12n,Q=10n**8n,ce=(a,b)=>a>=0n?(a+b-1n)/b:a/b,min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b,root=n=>{let l=0n,h=1n;while(h*h<n)h*=2n;while(h-l>1n){let m=(l+h)/2n;if(m*m>=n)h=m;else l=m}return h},ss=Array(160).fill(0n),pp=Array(160).fill(0n),xx=Array(160).fill(0n);s=s.map(BigInt);p=p.map(BigInt);
for(let [i,c]of z.cells.entries()){let x=BigInt(c.x),y=BigInt(c.y),h=y-x,a=s[i],b=s[i+1]-a,d=p[i],e=p[i+1]-d;for(let l=x;l<y;){let k=Number(l/1000n),r=min(y,BigInt(k+1)*1000n),u=l-x,v=r-x,L=v-u,M=v*v-u*u,N=v*v*v-u*u*u,f=LC/(h*h);if(LC%(h*h))throw Error('LC');ss[k]+=f*(3n*a*a*h*h*L+3n*a*b*h*M+b*b*N);pp[k]+=f*(3n*d*d*h*h*L+3n*d*e*h*M+e*e*N);xx[k]+=f*(6n*a*d*h*h*L+3n*(a*e+b*d)*h*M+2n*b*e*N);l=r}}
let Ns=ss.reduce((a,b)=>a+b,0n),Np=pp.reduce((a,b)=>a+b,0n),den=1024n*Ns*Np,RA=new Map,A=new Map,B=new Map,add=(m,k,w)=>m.set(k,(m.get(k)||0n)+w),f=i=>ce(max(-28n,28n-BigInt(i))*S,196n),sampled=0;for(let i=0;i<160;i++)for(let j=i;j<160;j++){let mult=i===j?1n:2n,d=ss[i]*pp[j]+pp[i]*ss[j],x=xx[i]*xx[j],r=BigInt(i+1),s=BigInt(j+1);add(RA,max(0n,4n*S/(r+s)-f(i)-f(j))/10n**9n,mult*512n*d);for(let m=-8;m<8;m++){let c=BigInt(m),cross=c<0n?r*s:BigInt(i*j),dist=root(ce((8n*(r*r+s*s)-2n*c*cross)*Q*Q,128n)),k=max(0n,S*Q/dist-f(i)-f(j))/10n**9n,w=32n*d-(2n*c+1n)*x,v=32n*d+(2n*c+1n)*x;if(w<0n||v<0n)throw Error('neg');add(A,k,mult*w);add(B,k,mult*v);sampled++}}for(let m of [RA,A,B])if([...m.values()].reduce((a,b)=>a+b,0n)!==den)throw Error('den');let pack=m=>[...m].sort((a,b)=>a[0]<b[0]?-1:1).map(([k,v])=>[String(k),String(v)]);return{den:String(den),ss:ss.map(String),pp:pp.map(String),xx:xx.map(String),sampled,radial:pack(RA),angular:pack(A),symmetric:pack(B)}}

function gateAudit(h,author){const S=10n**45n,T=10n**12n,ce=(a,b)=>(a+b-1n)/b,root=n=>{let l=0n,r=1n;while(r*r<=n)r*=2n;while(r-l>1n){let m=(l+r)/2n;if(m*m<=n)l=m;else r=m}return l},delta=68336000000n,epsSnum=3000575n,epsSden=142611000000n,epsPnum=151259324n,epsPden=68336000000n,loss=ce((epsSnum*epsPden+epsPnum*epsSden-epsSnum*epsPnum)*S,epsSden*epsPden),dist=root(loss*S)+1n,den=BigInt(h.den),a=-460947000000n,c=-318336000000n,U=-703856130097n;let rows=[];for(let o of author.out){let lam=BigInt(o.lambda),gates=[];for(let k of [0n,1000000n]){let s=delta-lam-k,sum=0n;for(let [l,w]of h[o.mode])sum+=BigInt(w)*ce(s*S,s+BigInt(l)*10n**9n);let p=ce(sum,den),r0=root((S-p)*(S-loss)),r1=root(p*loss)+1n,r=r0>r1?r0-r1:0n,b=o.kind==='hell'?S-r*r/S:p+dist>S?S:p+dist,test=ce(delta*b,s),actual={pass:test<=S,p:String(ce(p*T,S)),b:String(ce(b*T,S)),test:String(ce(test*T,S))};if(JSON.stringify(actual)!==JSON.stringify(k?o.next:o.ok))throw Error(o.mode+' '+k+' '+JSON.stringify(actual));gates.push(actual)}let L=a+c+lam,margin=L-U;if(String(L)!==o.L||String(margin)!==o.margin)throw Error('arithmetic');rows.push({mode:o.mode,kind:o.kind,lam:String(lam),L:String(L),margin:String(margin),gates})}return{loss:String(ce(loss*T,S)),dist:String(ce(dist*T,S)),rows}}

if(typeof require==='function'){const fs=require('fs'),read=f=>JSON.parse(fs.readFileSync(f,'utf8')),tr=read(process.argv[2]),a=read(process.argv[3]),g=read(process.argv[4]),z=grid(1,7),r=newRad(tr),h=histAlternate(z,tr.s.q,tr.p.q);for(let k of ['den','ss','pp','xx','radial','angular','symmetric'])if(JSON.stringify(h[k])!==JSON.stringify(a[k]))throw Error(k);console.log(JSON.stringify({radial:r,hist:h,gates:gateAudit(h,g)},null,2))}
