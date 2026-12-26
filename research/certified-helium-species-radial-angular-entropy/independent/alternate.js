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
function alternateHe(rad,ang,old){
 const O=q(0),I=q(1),s=10n**100n,down=x=>low(x,s),up=x=>N(low(N(x),s)),rd=x=>low(x,10n**15n);
 function logUnit(x){ck(cmp(x,I)>=0n&&cmp(x,q(2))<=0n,'log range');let y=D(S(x,I),A(x,I)),a=down(y),b=up(y),aa=down(pow(a,2)),bb=up(pow(b,2)),tl=a,th=b,l=O,h=O;for(let j=0;j<180;j++){l=down(A(l,D(tl,q(2*j+1))));h=up(A(h,D(th,q(2*j+1))));tl=down(M(tl,aa));th=up(M(th,bb));}return [M(q(2),l),M(q(2),A(h,D(th,M(q(361),S(I,bb)))))]}
 let ln2=logUnit(q(2));function logI(x){if(cmp(x,I)<0n){let z=logI(D(I,x));return[N(z[1]),N(z[0])]}let n=0;while(cmp(x,q(2))>0n){x=D(x,q(2));n++;}let z=logUnit(x);return [A(z[0],M(q(n),ln2[0])),A(z[1],M(q(n),ln2[1]))]}
 let pa=P(ang.obtuse_ground_interval[0]),m=N(P(ang.cos_ground_interval[1])),lam=M(q(3),m),t=I,Z=I,lam2=pow(lam,2);for(let i=1;i<=55;i++){t=D(M(t,lam2),q(2*i*(2*i+1)));Z=A(Z,t)}let nxt=D(M(t,lam2),q(112*113));let Zhi=A(Z,D(nxt,S(I,D(lam2,q(114*115))))),mean=S(M(lam,m),logI(Zhi)[1]),bin=A(M(pa,logI(M(q(2),pa))[0]),M(S(I,pa),logI(M(q(2),S(I,pa)))[0])),simple=M(q(3,2),pow(m,2));
 let et=I,ee=I;for(let j=1;j<=60;j++){et=D(M(et,lam),q(j));ee=A(ee,et)}let tilt=D(ee,A(I,ee));for(let [k,v] of [['meanTilt',mean],['meanSimple',simple],['binaryKL',bin],['tiltEventProbLower',tilt]])ck(cmp(rd(v),P(old.angular[k]))===0n,'angular '+k);ck(cmp(tilt,pa)>0n,'tilt nonwin');
 let rows=[];function cell(q0,d){let x=A(q0,d);ck(cmp(x,O)>0n,'domain');return S(M(x,logI(D(x,q0))[0]),d)}
 for(let a of rad.rows){let r=old.rows.find(x=>x.R===a.R),lo=P(a.groundMarginal[0]),hi=P(a.groundMarginal[1]),c=max(O,N(P(a.covariance[1]))),q11=pow(hi,2),q00=pow(S(I,lo),2),qq=[M(lo,S(I,lo)),M(hi,S(I,hi))];if(cmp(lo,q(1,2))<=0n&&cmp(hi,q(1,2))>=0n)qq.push(q(1,4));let q01=qq.reduce(max),pin=M(q(8),pow(c,2)),d=O;if(c[0])d=sum([cell(q11,N(c)),cell(q00,N(c)),cell(q01,c),cell(q01,c)]);
 let radBest=max(pin,d),joint=A(mean,radBest),jointBin=A(bin,radBest),bits=D(joint,ln2[1]);let vals={radialPinsker:pin,radialKL:d,radialBest:radBest,jointBest:joint,jointBinary:jointBin,jointBits:bits,maxSeparate:max(mean,radBest)};for(let [k,v] of Object.entries(vals))ck(cmp(rd(v),P(r[k]))===0n,'radial '+a.R+' '+k);ck(cmp(P(r.referenceQmax[0]),q11)===0n&&cmp(P(r.referenceQmax[1]),q00)===0n&&cmp(P(r.referenceQmax[2]),q01)===0n,'q max');rows.push({R:a.R,...Object.fromEntries(Object.entries(vals).map(([k,v])=>[k,str(rd(v))])),strict:cmp(c,O)>0n});
 }
 return {rows,angular:{mean:str(rd(mean)),simple:str(rd(simple)),bin:str(rd(bin)),tilt:str(rd(tilt))},strict:rows.filter(x=>x.strict).length};
}