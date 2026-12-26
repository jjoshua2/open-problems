const D=10n**80n;
const floor=(n,d)=>n<0n?-((-n+d-1n)/d):n/d,ceil=(n,d)=>-floor(-n,d);
const Q=(n,d=1)=>[floor(BigInt(n)*D,BigInt(d)),ceil(BigInt(n)*D,BigInt(d))],A=(a,b)=>[a[0]+b[0],a[1]+b[1]],N=a=>[-a[1],-a[0]],S=(a,b)=>A(a,N(b)),lo=a=>a.reduce((x,y)=>x<y?x:y),hi=a=>a.reduce((x,y)=>x>y?x:y);
const M=(a,b)=>{let x=a.flatMap(u=>b.map(v=>u*v));return[floor(lo(x),D),ceil(hi(x),D)]},B=(a,b)=>{if(b[0]<=0n)throw Error("divide");return[lo(a.flatMap(u=>b.map(v=>floor(u*D,v)))),hi(a.flatMap(u=>b.map(v=>ceil(u*D,v))))]};
function isqrt(n){if(n<0n)throw Error("sqrt");let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(b-a>1n){const m=(a+b)>>1n;if(m*m<=n)a=m;else b=m}return a}
const R=a=>[isqrt(a[0]*D),isqrt(a[1]*D)+1n];
function atan(k){let t=Q(1,k),s=Q(0);for(let i=0;i<140;i++){const u=B(t,Q(2*i+1));s=A(s,i%2?N(u):u);t=B(t,Q(k*k))}return[s[0],s[1]+B(t,Q(281))[1]]}
const pi=S(M(Q(16),atan(5)),M(Q(4),atan(239))),root=R(pi),inv=B(Q(1),root);
function taylor(x){let t=Q(1),s=t;for(let j=1;j<=320;j++){t=B(M(t,x),Q(j));let u=B(t,Q(2*j+1));s=A(s,j%2?N(u):u)}if(x[1]>=321n*D)throw Error("series tail");let u=B(B(M(t,x),Q(321)),Q(643));return[s[0]-u[1],s[1]]}

function verifyOblique(sel){let out=[];let sqrt3=R(Q(3));for(let row of sel.rows){let n=row.N,F=B(M(Q(2),pi),M(Q(n),sqrt3)),period2=M(F,Q(n*n));if(period2[0]<=16n*D)throw Error('torus period');for(let typ of ['oblique','triangle','control']){
let [[a,b],[c,d]]=row[typ];if(a*d-b*c!==n)throw Error('det');const norm=(x,y)=>x*x+x*y+y*y;const dot2=(x,y,u,v)=>2*x*u+2*y*v+x*v+y*u;let aa=norm(a,c),bb=norm(b,d),cc=dot2(a,c,b,d);
let det4=4*aa*bb-cc*cc;if(det4!==3*n*n)throw Error('gram');
let lower=B(M(F,Q(det4)),Q(4*(aa+bb)));if(lower[0]<=D)throw Error('metric lower');
// quotient enumeration modulo N; integer basis coordinates on torus, one image within R since period>4.
const key=(x,y)=>((x%n+n)%n)+','+((y%n+n)%n);let cosets=new Set;for(let i=0;i<n;i++)for(let j=0;j<n;j++)cosets.add(key(a*i+b*j,c*i+d*j));if(cosets.size!==n)throw Error('quotient');
let hist={},shell=[],all=[];
for(let i=-3;i<=3;i++)for(let j=-3;j<=3;j++)if(i||j){let x=a*i+b*j,y=c*i+d*j,q=norm(x,y),r2=M(F,Q(q));hist[q]=(hist[q]||0)+1;if(r2[1]<=4n*D)shell.push([x,y,q]);else if(r2[0]<=4n*D)throw Error('radius ambiguous');all.push([q,x,y]);}
if(new Set(shell.map(([x,y])=>key(x,y))).size!==shell.length||shell.some(([x,y])=>key(x,y)==='0,0'))throw Error('images');
let angle=0,angleTests=[];for(let i=0;i<shell.length;i++)for(let j=i+1;j<shell.length;j++){let [x,y,q]=shell[i],[u,v,p]=shell[j],z=dot2(x,y,u,v);let yes=z>0&&25*z*z>=16*q*p&&25*z*z<=36*q*p;angle+=yes?1:0;angleTests.push({i,j,z,qp:q*p,yes});}
let E=N(M(Q(2),inv)),terms=[];for(let [q0,m] of Object.entries(hist)){let q=Number(q0),r2=M(F,Q(q)),part=S(B(Q(1),R(r2)),M(M(Q(2),inv),taylor(r2)));if(part[1]<0n)throw Error('negative upper');part[0]=part[0]<0n?0n:part[0];E=A(E,M(Q(m),part));terms.push({q,m,part:part.map(String)})}
// erfc(r)/r<= e^-r²/(sqrt(pi) r²) <= 2^-k²/k² for max coordinate k>=4, since r²>i²+j², e>2 and sqrt(pi)>1. 8k points per ring. 
const tail=B(Q(2,2n**16n),S(Q(1),Q(1,2n**9n)));E=[E[0],E[1]+tail[1]];
let cpoint=Q(...row.c.split('/')),margin=S(N(E),cpoint);
out.push({id:row.id,typ,n,M:row[typ],gram:[aa,bb,cc],lower:lower.map(String),period2:period2.map(String),cosets:cosets.size,shell,degree:shell.length,angle,angleTests,terms,E:E.map(String),tail:tail.map(String),margin:margin.map(String),pass:margin[0]>0n});
}}return out}

function annulus(sel){let out=[];let norm=(x,y)=>x*x+x*y+y*y;for(let r of sel.rows){let n=r.N,ambient=[];for(let x=-2*n;x<=2*n;x++)for(let y=-2*n;y<=2*n;y++)if(norm(x,y)===n)ambient.push([x,y]);for(let typ of ['oblique','triangle','control']){let [[a,b],[c,d]]=r[typ],hit=ambient.filter(([x,y])=>(d*x-b*y)%n===0&&(-c*x+a*y)%n===0);out.push({id:r.id,typ,ambientCount:ambient.length,ambient,hitCount:hit.length,hit,average:[hit.length,ambient.length]})}}return out}

function checks(sel,rows){const S=10n**80n;let stress=rows.map(r=>({id:r.id,typ:r.typ,hypothetical_c:"221/200",pass:-BigInt(r.E[1])*200n>221n*S,fail:-BigInt(r.E[0])*200n<221n*S}));let bad=JSON.parse(JSON.stringify(sel));bad.rows[0].oblique[0][0]++;let rejected=false;try{verifyOblique(bad)}catch(e){rejected=e.message==='det'}if(!rejected)throw Error('bad geometry accepted');return {stress,rejected};}
if(typeof module==='object')module.exports={verifyOblique,annulus,checks};