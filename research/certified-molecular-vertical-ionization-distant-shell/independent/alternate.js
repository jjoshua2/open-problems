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

function alternate(I,out){
const cc=(x,m)=>{if(!x)throw Error(m)},eq=(x,y)=>cmp(x,y)===0n,check=(x,y,m)=>cc(eq(x,P(y)),m),poly=(a,b)=>{let c=Array(a.length+b.length-1).fill(q(0));for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=A(c[i+j],M(a[i],b[j]));return c},der=a=>a.slice(1).map((v,i)=>M(v,q(i+1))),sq=a=>poly(a,a),integ=a=>sum(a.map((v,i)=>D(v,q(i+1))));
let F=[0,0,1,-2,1].map(x=>q(x)),f2=sq(F),s=[q(1),q(1)],s2=sq(s),d=der(F),dd=der(d),u=poly(dd,s).map((v,i)=>A(v,M(q(2),d[i]||q(0)))),n=integ(poly(f2,s2)),mu=D(integ(poly(f2,s)),n),m2=D(integ(f2),n),T=D(integ(poly(sq(d),s2)),M(q(2),n)),T2=D(integ(sq(u)),M(q(4),n)),conv=A(q(1),D(q(1,256),n));let radial={norm:n,mu,m2,T,T2,conv};for(let [k,v] of Object.entries(radial))check(v,out.rows.radial[k],k);
let C=P(out.rows.radial.sqrtConvBound),K=P(out.rows.radial.lapBound);cc(cmp(sq([C])[0],conv)>0n&&cmp(sq([K])[0],T2)>0n,"sqrt");
let result=[],counts=0,passes=0;for(let [i,r] of I.cases.entries()){let a=out.rows.cohort[i],best=null,idx=0;
for(let L=0;L<=100;L++){let Mdim=(L+1)**2;if(Mdim<=r.k)continue;let Sangle=0,Nangle=0;for(let l=0;l<=L;l++){Sangle+=(2*l+1)*l*(l+1);Nangle+=2*l+1}cc(Nangle===Mdim&&2*Sangle===L*(L+2)*Mdim,"angle");let aa=S(M(q(r.Z-r.m),mu),A(q(2*r.Z*r.k,Mdim),M(C,q(r.k*Math.max(0,r.m-1),L+1)))),bb=A(A(T,M(m2,q(Sangle,2*Mdim))),M(q(r.k,Mdim),A(K,q(L*(L+1),2))));let t=a.blocks[idx++];cc(t.L===L&&t.Mdim===Mdim,"count");check(aa,t.a,"a");check(bb,t.b,"b");counts++;if(aa[0]<=0n){cc(!t.pass,"negative reserve");continue;}let R=max(D(M(q(2),bb),aa),M(q(2),P(r.r0))),eta=D(S(M(aa,R),bb),pow(R,2));check(R,t.R,"R");check(eta,t.eta,"eta");cc(t.pass===(eta[0]>0n),"pass");if(t.pass)passes++;if(t.pass&&(!best||cmp(eta,P(best.eta))>0n))best=t;}
cc(idx===a.blocks.length&&JSON.stringify(best)===JSON.stringify(a.best),"best");result.push({id:r.id,best});}
let geo=[];for(let r of I.sources){let c=I.cases.find(v=>v.id===r.id),m=r.params,coords=m.geometry.map(v=>v.r.map(P)),ctr=coords.length===4?[D(A(coords[0][0],coords[3][0]),q(2)),D(A(coords[0][1],coords[3][1]),q(2)),q(0)]:coords[0],rad=coords.map(x=>sum(x.map((v,i)=>pow(S(v,ctr[i]),2)))),Z=m.geometry.reduce((z,v)=>z+{H:1,He:2,B:5,C:6}[v.el],0);
cc(Z===c.Z&&m.N_up===m.N_dn&&c.k===m.N_dn-1&&c.m===m.N_up+m.N_dn-1&&Z-c.m-1===m.charge&&m.basis==="none"&&rad.every(v=>cmp(v,pow(P(c.r0),2))<0n),"source geometry");geo.push({id:r.id,center:ctr.map(str),radiusSquared:rad.map(str),r0:c.r0,Z:c.Z,m:c.m,k:c.k});}
cc(JSON.stringify(geo)===JSON.stringify(out.geometry),"geometry exact");return {radial:Object.fromEntries(Object.entries(radial).map(([k,v])=>[k,str(v)])),counts,passes,geo,result};}

// Call alternate(input JSON, author rows JSON); all calculations exact.
