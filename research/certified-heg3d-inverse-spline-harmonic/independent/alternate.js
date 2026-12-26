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

function alt(I,prior,near,rows,late){
const check=(x,m)=>{if(!x)throw Error(m)},eq=(a,b)=>cmp(a,b)===0n,la=(a,b)=>{let r=Array(a.length+b.length-1).fill(q(0));for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)r[i+j]=A(r[i+j],M(a[i],b[j]));return r};
const dec=x=>Number(x[0]*10n**12n/x[1])/1e12;
function shape(params,free){let J=20+free.length,cs=params.slice(7).map(x=>M(P(x),q(8))),b=[q(1)];for(let a of params.slice(0,7).map(P)){let r=[q(1,2),N(a),q(1,2)];b=la(la(b,r),r)}let cols=[];for(let i=0;i<7+free.length;i++){let d=J-(b.length-1)/2;cols.push([...Array(d).fill(q(0)),...b,...Array(d).fill(q(0))]);b=la(b,[q(-1,2),q(1),q(-1,2)])}
function knots(b){let a=Array(2*J+7).fill(q(0));for(let i=0;i<b.length;i++)for(let k=0;k<=6;k++)a[i+6-k]=A(a[i+6-k],M(b[i],q((-1n)**BigInt(k)*comb(6,k))));return a}
function deriv(kn,s,k){let o=q(0);for(let i=0;i<kn.length;i++){let t=S(q(i-J-3),s);if(t[0]>0n)o=A(o,M(kn[i],pow(t,6-k)))}return M(o,q((-1n)**BigInt(k),fac[6-k]))}
let ks=cols.map(knots);let m=[cols.map(sum),...cs.flatMap(s=>[ks.map(k=>deriv(k,s,0)),ks.map(k=>deriv(k,s,1))])].map((r,i)=>[...r.slice(0,7),S(q(i===0?1:0),sum(free.map((s,j)=>M(P(s),r[7+j]))))]);
for(let j=6;j>=0;j--){let k=m.findIndex((r,i)=>i<=j&&r[j][0]!==0n);check(k>=0,"pivot");[m[j],m[k]]=[m[k],m[j]];let v=m[j][j];m[j]=m[j].map(x=>D(x,v));for(let i=0;i<j;i++){let v=m[i][j];m[i]=m[i].map((x,z)=>S(x,M(v,m[j][z])))}}
let cf=[];for(let j=0;j<7;j++)cf.push(S(m[j][7],sum(cf.map((v,i)=>M(v,m[j][i])))));cf.push(...free.map(P));b=Array.from({length:2*J+1},(_,i)=>sum(cols.map((c,j)=>M(c[i],cf[j]))));let kn=knots(b);
check(eq(sum(b),q(1))&&eq(deriv(kn,q(0),0),q(1,2))&&cs.every(s=>!deriv(kn,s,0)[0]&&!deriv(kn,s,1)[0]),"contact");
let bounds=[];for(let n=0;cmp(q(n),cs[0])<0n;n++){let l=q(n),r=min(q(n+1),cs[0]);let z=Array.from({length:5},(_,k)=>D(sum(kn.map((v,i)=>{let t=q(i-J-3);return cmp(t,l)>0n?M(v,M(pow(S(t,l),4-k),pow(S(t,r),k))):q(0)})),q(24)));check(z.every(v=>v[0]>=0n),"Bernstein");bounds.push(z.map(str))}
let g0=M(q(-8),deriv(kn,q(0),1)),m2=D(sum(b.map((v,i)=>M(v,q(2*(i-J)**2+1,2)))),q(64)),L=D(sum(b.map((v,i)=>M(abs(v),q(2*(i-J)**2+1,2)))),q(64));
return {b,cs,H:s=>deriv(kn,s,0),Hp:s=>deriv(kn,s,1),g0,m2,L,bounds};}
let x=shape(["-.987","-.902","-.753","-.582","-.191",".101",".62394","1.1422","1.871","2.245"],["-1.078496",".509093","-.309343"]),y=shape(["-.989879","-.906603","-.751100","-.602524","-.225999",".085618",".609645","1.133376","1.838980","2.219489"],[]);
check(x.bounds.length===10&&y.bounds.length===10,"cells");
let out=[],cw=0,cn=0,q1=0;
for(let i=0;i<I.rows.length;i++){let r=I.rows[i],a=rows[i],v=r.shape==="extended"?x:y,z=near.find(n=>r.id?n.id===r.id:!n.id&&n.rs===r.rs),old=(r.id?prior.rows:prior.tdl).find(n=>r.id?n.id===r.id:n.rs===r.rs);check(JSON.stringify(r)===JSON.stringify(z),"prior nearest");check(r.c===old.c,"prior c");let rho=P(r.scale),d=P(r.mean_D_lower),s=D(M(q(8),d),rho),C=A(D(v.g0,rho),M(q(3,4),M(pow(rho,2),v.m2))),B=M(q(2),S(C,P(r.c))),u=D(M(q(2),v.H(s)),d),g=M(q(2),S(v.H(s),M(s,v.Hp(s)))),h=A(D(q(1),d),D(S(B,u),g)),clip=A(M(q(2),D(v.g0,rho)),B);let chk=(name,value)=>check(eq(P(a[name]),value),name);for(let [k,w] of Object.entries({C,B,UatD:u,slope:g,upper:h,harmonic:D(q(1),h),clipUpper:clip,clipHarmonic:D(q(1),clip)}))chk(k,w);check(g[0]>0n&&cmp(u,B)>=0n&&cmp(h,clip)<0n&&h[0]>0n,"inverse");
for(let t of a.reciprocal){let k=P(t.k),a0=S(q(1),M(q(1,2),M(pow(M(k,rho),2),v.L)));check(a0[0]>0n&&eq(a0,P(t.a))&&eq(D(B,a0),P(t.weightedCap))&&eq(D(a0,g),P(t.tangentCoeff))&&eq(D(M(pow(k,2),B),M(q(3),a0)),P(t.unweightedCap)),"q");if(r.id){let n=+r.id.split("_")[1],ct=0;for(let l=-10;l<=10;l++)for(let m=-10;m<=10;m++)for(let j=-10;j<=10;j++){let d2=l*l+m*m+j*j;if(!d2||(l+m+j)%2)continue;let lo=D(M(q(9*d2**3),pow(pi[0],4)),q(n*n)),hi=D(M(q(9*d2**3),pow(pi[1],4)),q(n*n));if(cmp(hi,pow(k,6))<=0n)ct++;else check(cmp(lo,pow(k,6))>0n,"mode");}check(ct===t.modeCount,"count");check(cmp(D(M(q(9*121**3),pow(pi[0],4)),q(n*n)),pow(k,6))>0n,"coverage");}let p=old.reciprocal.find(p=>eq(P(p.Q),k));check((p?.cap||null)===t.prior,"q prior");if(p){check(!t.strict&&cmp(P(t.unweightedCap),P(p.cap))>=0n,"q nonwin");q1++}}
for(let t of a.real){let p=old.real.find(p=>p.b===t.b),b=P(t.b),G=M(q(2),v.H(D(M(q(8),b),rho))),w=D(B,G),cnt=M(b,w);check(p.cap===t.prior&&eq(G,P(t.G))&&eq(w,P(t.I))&&eq(cnt,P(t.count)),"real");let win=cmp(cnt,P(p.cap))<0n;check(win===t.strict,"real strict");if(win)cw++;else cn++}
out.push({id:r.id||null,rs:r.rs,harmonic:dec(D(q(1),h)),clipHarmonic:dec(D(q(1),clip)),modes:a.reciprocal.map(t=>t.modeCount)});}
let rr=I.rows.at(-1),B=P(rows.at(-1).B),rho=P(rr.scale);for(let t of late){let b=P(t.b),G=M(q(2),y.H(D(M(q(8),b),rho))),w=D(B,G),cnt=M(b,w);check(eq(G,P(t.G))&&eq(w,P(t.I))&&eq(cnt,P(t.count))&&cmp(cnt,P(t.old))>=0n&&!t.strict,"late");}
return {out,cw,cn,q1,late:late.length,bernstein:{extended:x.bounds,local2:y.bounds}}}

// Call alt(inputs, decoded original prior archive, prior nearest rows, rows1..7, late controls). Exact checks; decimal summaries are truncated for display. 
