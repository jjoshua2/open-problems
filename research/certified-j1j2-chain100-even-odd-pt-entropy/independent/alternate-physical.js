const gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t;}return a<0n?-a:a;};
function q(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error('zero');if(b<0n){a=-a;b=-b;}let g=gcd(a,b);return[a/g,b/g];}
const P=s=>{let z=String(s);if(z.includes('/'))return q(...z.split('/'));let[a,b='']=z.split('.');return q(a+b,10n**BigInt(b.length));},A=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>q(a[0]*b[0],a[1]*b[1]),N=a=>q(-a[0],a[1]),S=(a,b)=>A(a,N(b)),D=(a,b)=>q(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>q(a[0]**BigInt(n),a[1]**BigInt(n)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.join('/'),abs=a=>a[0]<0n?N(a):a,min=(a,b)=>cmp(a,b)<=0n?a:b,max=(a,b)=>cmp(a,b)>=0n?a:b,sum=a=>a.reduce(A,q(0));
function ck(c,m){if(!c)throw Error(m);}
const comb=(n,k)=>{let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n+1-j)/BigInt(j);return x;},fac=[1n];for(let j=1;j<=64;j++)fac.push(fac[j-1]*BigInt(j));
function atan(d,n){let t=sum(Array.from({length:n},(_,j)=>q(j%2?-1:1,BigInt(2*j+1)*BigInt(d)**BigInt(2*j+1))));let s=A(t,q(n%2?-1:1,BigInt(2*n+1)*BigInt(d)**BigInt(2*n+1)));return[min(t,s),max(t,s)];}
const a=atan(5,32),b=atan(239,16),pi=[S(M(q(16),a[0]),M(q(4),b[1])),S(M(q(16),a[1]),M(q(4),b[0]))];
function sqrtI(x){let scale=10n**35n,lo=0n,hi=scale;while(hi*hi*x[1]<=x[0]*scale*scale)hi*=2n;while(hi-lo>1n){let m=(lo+hi)/2n;if(m*m*x[1]<=x[0]*scale*scale)lo=m;else hi=m;}return[q(lo,scale),q(hi,scale)];}
const ci=[D(q(1),sqrtI(pi[1])[1]),D(q(1),sqrtI(pi[0])[0])];
function low(x,scale=10n**18n){let n=x[0]*scale/x[1];if(x[0]<0n&&x[0]*scale%x[1])n--;return q(n,scale);}
function physicalAlt(C,E,old){
 let O=q(0),I=q(1),S80=10n**80n,down=x=>low(x,S80),up=x=>N(low(N(x),S80));
 function logI(x){if(cmp(x,I)<0n){let v=logI(D(I,x));return[N(v[1]),N(v[0])]}let y=D(S(x,I),A(x,I)),yl=down(y),yh=up(y),lo=O,hi=O,tl=yl,th=yh,yl2=down(pow(yl,2)),yh2=up(pow(yh,2));ck(cmp(yh2,I)<0n,'log range');for(let j=0;j<350;j++){lo=down(A(lo,D(tl,q(2*j+1))));hi=up(A(hi,D(th,q(2*j+1))));tl=down(M(tl,yl2));th=up(M(th,yh2));}return [M(q(2),lo),M(q(2),A(hi,D(th,M(q(701),S(I,yh2)))))]}
 let ln2=logI(q(2)),results=[];for(let x of E.rows){let j=x.j,g=q(j,10),u=D(q(...x.U),q(100)),r=old.rows.find(z=>z.j===j),l3=min(A(q(-1,4),D(g,q(4))),M(q(-3,4),g)),h3=A(q(1,2),D(g,q(4))),l=min(I,C.filter(c=>c.j===j).map(c=>q(c.lo,c.scale)).reduce(max,l3)),h=C.filter(c=>c.j===j).map(c=>q(c.hi,c.scale)).reduce(min,h3);
 ck(cmp(P(r.LPT),l)===0n&&cmp(P(r.UPT),h)===0n&&cmp(P(r.U),u)===0n,'bounds');
 let pL=min(M(q(-3,4),g),A(q(-1,2),D(g,q(4)))),pH=D(A(I,g),q(4)),a=D(S(u,pL),S(pH,pL)),b=D(S(l,pL),S(pH,pL));ck(cmp(a,O)>0n&&cmp(a,b)<0n&&cmp(b,I)<0n,'entropy');
 let KL=A(M(a,logI(D(a,b))[0]),M(S(I,a),logI(D(S(I,a),S(I,b)))[0]));let bits=D(KL,ln2[1]),pin=M(q(2),pow(S(b,a),2));ck(cmp(low(KL,10n**12n),P(r.entropyNats))===0n&&cmp(low(bits,10n**12n),P(r.entropyBits))===0n&&cmp(low(pin,10n**12n),P(r.pinsker))===0n,'entropy round');
 let thermal=[];for(let z of r.thermal){let e=A(u,M(P(z.T),ln2[1])),calc=(L,H)=>max(O,D(S(L,e),S(H,L))),v=calc(l,h),t=calc(l3,h3),b0=calc(S(q(-1,4),M(q(3,4),g)),A(q(3,4),D(g,q(4))));
 ck([['lower',v],['triple',t],['bond',b0]].every(([k,f])=>cmp(low(f,10n**12n),P(z[k]))===0n),'neg round');ck(z.strict===(cmp(v,O)>0n)&&z.gain===(cmp(v,t)>0n)&&z.rescue===(cmp(t,O)===0n&&cmp(v,O)>0n),'flags');thermal.push({T:z.T,lower:str(low(v,10n**12n)),strict:z.strict,gain:z.gain,rescue:z.rescue});}
 let th=old.thresholds.find(x=>x.j===j);ck(cmp(S(S(l,u),M(P(th.Tlower),P(".693148"))),O)>0n&&cmp(S(S(l,u),M(P(th.next),P(".693148"))),O)<0n,'threshold');results.push({j,entropyNats:str(low(KL,10n**12n)),entropyBits:str(low(bits,10n**12n)),thermal,threshold:th});
 }
 return {results,strict:results.flatMap(x=>x.thermal).filter(x=>x.strict).length,gain:results.flatMap(x=>x.thermal).filter(x=>x.gain).length,rescue:results.flatMap(x=>x.thermal).filter(x=>x.rescue).length};
}