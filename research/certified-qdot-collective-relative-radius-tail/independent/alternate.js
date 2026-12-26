function independent(I,G,T,F,R) {
const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a<0n?-a:a};
const rat=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}let g=gcd(n,d);return [n/g,d/g]};
const p=s=>{s=String(s);if(s.includes('/'))return rat(...s.split('/'));if(s.includes('.')){const k=s.length-s.indexOf('.')-1;return rat(s.replace('.',''),10n**BigInt(k))}return rat(s)};
const a=(x,y)=>rat(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),m=(x,y)=>rat(x[0]*y[0],x[1]*y[1]),d=(x,y)=>rat(x[0]*y[1],x[1]*y[0]),s=(x,y)=>a(x,rat(-y[0],y[1])),c=(x,y)=>x[0]*y[1]-y[0]*x[1];
const min=(x,y)=>c(x,y)<=0n?x:y,max=(x,y)=>c(x,y)>=0n?x:y,z=rat(0),o=rat(1),P=10n**45n;
const floor=(x,D=P)=>{let n=x[0]*D;return rat(n>=0n?n/x[1]:-((-n+x[1]-1n)/x[1]),D)},ceil=(x,D=P)=>{let y=floor(rat(-x[0],x[1]),D);return rat(-y[0],y[1])};
function upperRoot(x){if(c(x,z)<0n)throw Error("negative root");let target=x[0]*P*P,lo=0n,hi=1n;while(hi*hi*x[1]<target)hi*=2n;while(hi-lo>1n){let k=(lo+hi)/2n;if(k*k*x[1]>=target)hi=k;else lo=k}return rat(hi,P)}
// Alternating e^-u with dyadic range scaling and interval squaring.
function ex(x){let k=0;while(c(x,o)>0n){x=d(x,rat(2));k++}let u=o,term=o,lo,hi;for(let j=1;j<=61;j++){term=d(m(term,x),rat(j));u=j%2?s(u,term):a(u,term);if(j===60)hi=ceil(u);if(j===61)lo=floor(u)}for(let j=0;j<k;j++){lo=floor(m(lo,lo));hi=ceil(m(hi,hi))}return [lo,hi]}
function shell(n){let degeneracy=1,E=0;while(n){let fill=Math.min(degeneracy,n);E+=fill*degeneracy;n-=fill;degeneracy++}return E}
let results=[];
for(const row of R){let q=I.targets.find(x=>x.id===row.id),N=q.n,w=p(q.w),A=shell(q.a)+shell(q.b)-1,M=N*(N-1)/2,ground=row.z==="ground",prior=ground?G.rows.find(x=>x.id===row.id):T.thermal.find(x=>x.id===row.id&&String(x.betaomega)===row.z),rad=ground?prior.radius2:prior.rad2,com=ground?o:p(prior.COM_y[0]),exc=ground?z:p(F.find(x=>x.id===row.id&&x.z===row.z).free_exc_upper);
if(A!==row.A||c(exc,p(row.exc_upper)))throw Error("input mismatch");
let Sh=s(m(rat(N),p(rad[1])),d(com,w)),C=p(prior.C[1]),K2=s(m(m(w,w),Sh),p(prior.C[0])),h=d(K2,m(w,rat((A-1)**2))),j2=d(m(rat(N),m(C,C)),m(rat(M**3),w));
for(let j=5;j<=10;j++){let x=rat(A*j,5),tail=max(z,s(o,min(upperRoot(m(x,min(j2,h))),m(x,h)))),hi=min(o,d(m(w,Sh),x)),poly=o,term=o;for(let l=1;l<A;l++){term=d(m(term,x),rat(l));poly=a(poly,term)}const [el,eh]=ex(x);let flo=max(z,s(m(el,poly),exc)),fhi=min(o,a(m(eh,poly),exc)),gain=s(tail,fhi),r=row.cases[j-5],D=10n**12n;
if(c(x,p(r.Y_cut))||c(tail,p(r.actual_lower))<0n||c(hi,p(r.actual_upper))>0n||c(flo,p(r.free_lower))<0n||c(fhi,p(r.free_upper))>0n||c(max(z,gain),p(r.gain_lower))<0n||(c(gain,z)>0n)!==r.strict)throw Error("noncontained "+row.id+" "+row.z+" "+j);
const f=x=>x.join('/');results.push({id:row.id,z:row.z,x:f(x),A,strict:r.strict,actual:[f(floor(tail,D)),f(ceil(hi,D))],free:[f(floor(flo,D)),f(ceil(fhi,D))],gain:f(floor(max(z,gain),D))});
}
}
return results;
}
if(typeof require!=='undefined'&&require.main===module){const fs=require('fs');console.log(JSON.stringify(independent(...process.argv.slice(2).map(f=>JSON.parse(fs.readFileSync(f,'utf8')))),null,2));}
