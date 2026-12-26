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
function hor(H,y){return H.slice().reverse().reduce((r,c)=>A(M(r,y),c),q(0));}

function alternate(prior,sel,rows){
let Scl=10n**18n,cc=(x,m)=>{if(!x)throw Error(m)},eq=(a,b)=>cmp(a,b)===0n,check=(a,b,m)=>cc(eq(a,P(b)),m),prevPi=prior.pi.map(P),sqrt3=prior.sqrt3.map(P),down=a=>q(a[0]*Scl/a[1],Scl),up=a=>q((a[0]*Scl+a[1]-1n)/a[1],Scl);
cc(cmp(prevPi[0],pi[0])<=0n&&cmp(prevPi[1],pi[1])>=0n,"pi enclosure");cc(cmp(pow(sqrt3[0],2),q(3))<0n&&cmp(pow(sqrt3[1],2),q(3))>0n,"sqrt3");
function trig(x,odd,n){return sum(Array.from({length:n},(_,k)=>M(q((-1n)**BigInt(k),fac[2*k+odd]),pow(x,2*k+odd))))}
function tan(fr){let z=M(prevPi[0],fr),s=trig(z,1,24),c=trig(z,0,25);cc(cmp(z,D(pi[0],q(2)))<0n&&s[0]>0n&&c[0]>0n,"angle");return down(D(s,c))}
function cos(fr){return up(trig(M(prevPi[0],fr),0,25))}
function cubeFloor(v){let n=v[0]*Scl**3n/v[1],x=1n;while(x**3n<n)x*=2n;while(true){let y=(2n*x+n/(x*x))/3n;if(y>=x)break;x=y}while((x+1n)**3n<=n)x++;while(x**3n>n)x--;return q(x,Scl)}
function cost(f){return S(M(q(3),cubeFloor(f)),q(3))}
function tcost(t){return D(M(pow(S(t,q(1)),2),A(t,q(2))),t)}
let B=P(prior.budget),d6=P(prior.degreeRows[0].cost),oldgood=P("942059113570/1000000000000"),out=[];
cc(eq(P(rows.B),B)&&eq(P(rows.degreeCost),d6)&&eq(P(rows.oldDegreeLower),S(q(1),P(prior.degreeRows[0].probabilityUpper))),"anchors");
for(let [i,r] of [sel.selected,...sel.controls].entries()){let z=rows.rows[i],d=r.angleDeviationDeg,eta=P(r.facetExcess),tlo=P(r.nearestLow),thi=P(r.nearestHigh),t=[],cs=[];
for(let [j,sign] of [-1,1].entries()){let p=tan(q(60+sign*d,360)),v=tan(q(300-sign*d,1800)),F=down(D(A(p,M(q(5),v)),M(q(2),sqrt3[1]))),c=cost(F);check(p,z.angular[j].tanSolo,"solo");check(v,z.angular[j].tanOther,"other");check(F,z.angular[j].F,"F");check(c,z.angular[j].cost,"cost");t.push(c)}
let lo=min(...t),theta=q(60-d,180),c=cos(theta),h=min(eta,S(D(q(1),c),q(1))),v=tan(D(theta,q(2))),F=down(A(q(1),D(M(h,v),M(q(2),sqrt3[1])))),rad=cost(F);
for(let [a,b] of [[lo,z.angularCost],[c,z.facet.cosUpper],[h,z.facet.shiftUsed],[v,z.facet.baseTanLower],[F,z.facet.F],[rad,z.facet.cost]])check(a,b,"facet");
cc(cmp(M(A(q(1),h),c),q(1))<=0n,"apex");
let cl=tcost(tlo),cu=tcost(thi);check(cl,z.nearestCosts[0],"tlo");check(cu,z.nearestCosts[1],"thi");let costs=[d6,lo,rad,cl,cu],mn=costs.reduce(min),bad=min(q(1),up(D(B,mn))),lower=S(q(1),bad),joint=max(q(0),S(oldgood,bad)),rhi=M(thi,A(q(1),eta));for(let [a,b] of [[mn,z.minCost],[bad,z.badUpper],[lower,z.jointLower],[joint,z.jointOldShellLower],[rhi,z.facetDistanceUpper]])check(a,b,"events");cc((lower[0]>0n)===z.positive&&eq(lower,P(rows.oldDegreeLower))===z.matchesDegree&&cmp(rhi,q(31,20))<0n,"scope");out.push({i,angleCost:str(lo),facetCost:str(rad),nearestCosts:[str(cl),str(cu)],min:str(mn),joint:str(lower),shell:str(joint),limiter:["degree","angular","facet","nearest","nearest"][costs.findIndex(x=>eq(x,mn))]});}
let R=P(rows.rows[0].facetDistanceUpper),x=M(q(4),pow(R,2)),guards=[2,5,6,7,8].map(N=>({N,triangularDistinctGuard:cmp(q(N),x)>0n,squareDistinctGuard:cmp(M(q(N,2),sqrt3[0]),x)>0n}));return {rows:out,guards};
}
// Call alternate(prior rows, selection, author rows) exact.
