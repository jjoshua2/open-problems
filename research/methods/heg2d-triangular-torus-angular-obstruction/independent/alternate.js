function audit(F){
const S=10n**105n,fl=(a,b)=>a<0n?-((-a+b-1n)/b):a/b,ce=(a,b)=>-fl(-a,b),I=(a,b=1n)=>[fl(BigInt(a)*S,BigInt(b)),ce(BigInt(a)*S,BigInt(b))],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>{let z=a.flatMap(x=>b.map(y=>x*y));return[fl(z.reduce((x,y)=>x<y?x:y),S),ce(z.reduce((x,y)=>x>y?x:y),S)]},div=(a,b)=>{if(b[0]<=0n)throw Error('den');let z=a.flatMap(x=>b.map(y=>[fl(x*S,y),ce(x*S,y)]));return[z.reduce((x,y)=>x<y[0]?x:y[0],z[0][0]),z.reduce((x,y)=>x>y[1]?x:y[1],z[0][1])]},sqrt=a=>{let rt=x=>{if(x<0n)throw Error('sqrt');let t=1n<<BigInt(Math.ceil(x.toString(2).length/2)+1);while(true){let z=(t+x/t)/2n;if(z>=t)return t;t=z}};return[rt(a[0]*S),rt(a[1]*S)+1n]},assert=(x,s)=>{if(!x)throw Error(s)};
function atan(k){let sum=I(0),K=BigInt(k);for(let j=0;j<180;j++){let t=I(1n,BigInt(2*j+1)*K**BigInt(2*j+1));sum=add(sum,j%2?neg(t):t)}return[sum[0],sum[1]+I(1n,361n*K**361n)[1]]}
let pi=sub(mul(I(16),atan(5)),mul(I(4),atan(239))),rootpi=sqrt(pi),root3=sqrt(I(3));
function boys(x){let term=I(1),sum=term;for(let j=1;j<=360;j++){term=div(mul(term,x),I(j));let u=div(term,I(2*j+1));sum=add(sum,j%2?neg(u):u)}assert(x[1]<360n*S,'remainder');let rem=div(div(mul(term,x),I(361)),I(723));return[sum[0]-rem[1],sum[1]]}
let out=[],sel=JSON.parse(F['selection.json']),old=JSON.parse(F['rows.json']);
for(let r of sel.rows)for(let typ of ['oblique','triangle','control']){
 const n=r.N,[[a,b],[c,d]]=r[typ],det=a*d-b*c;assert(det===n,'index');
 // q = (2x+y)^2/4 +3y²/4; dot via same Cartesian numerator.
 let q=(x,y)=>((2*x+y)**2+3*y*y)/4,dot2=(x,y,u,v)=>((2*x+y)*(2*u+v)+3*y*v)/2,F0=div(mul(I(2),pi),mul(I(n),root3));
 let aa=q(a,c),bb=q(b,d),ab=dot2(a,c,b,d);
 assert(4*aa*bb-ab*ab===3*n*n,'gram');
 // Direct positive determinant of F0*Gram - I; alternate eigenvalue floor.
 let x=sub(mul(F0,I(aa)),I(1)),y=sub(mul(F0,I(bb)),I(1)),z=mul(F0,I(ab,2)),pd=sub(mul(x,y),mul(z,z));assert(x[0]>0n&&pd[0]>0n,'pd');
 assert(mul(F0,I(n*n))[0]>16n*S,'period');let key=(x,y)=>((x%n+n)%n)+','+((y%n+n)%n),cosets=new Set;for(let i=0;i<n;i++)for(let j=0;j<n;j++)cosets.add(key(a*i+b*j,c*i+d*j));assert(cosets.size===n,'cosets');
 let shell=[],sum=neg(div(I(2),rootpi)),cache=new Map(),hist={};
 for(let i=-3;i<=3;i++)for(let j=-3;j<=3;j++)if(i||j){let u=a*i+b*j,v=c*i+d*j,Q=q(u,v),r2=mul(F0,I(Q));hist[Q]=(hist[Q]||0)+1;if(r2[1]<4n*S)shell.push([u,v,Q]);else assert(r2[0]>4n*S,'radius');let f=cache.get(Q);if(!f){f=sub(div(I(1),sqrt(r2)),div(mul(I(2),boys(r2)),rootpi));assert(f[1]>0n,'erfc');if(f[0]<0n)f[0]=0n;cache.set(Q,f)}sum=add(sum,f)}
 assert(new Set(shell.map(([u,v])=>key(u,v))).size===shell.length&&!shell.some(([u,v])=>key(u,v)==='0,0'),'unique');
 let ang=0;for(let j=0;j<shell.length;j++)for(let k=0;k<j;k++){let [u,v,Q]=shell[j],[x,y,P]=shell[k],z=dot2(u,v,x,y);if(z>0&&25*z*z>=16*P*Q&&25*z*z<=36*P*Q)ang++}
 let tail=div(I(2,2n**16n),sub(I(1),I(1,2n**9n)));sum[1]+=tail[1];let margin=sub(neg(sum),I(...r.c.split('/').map(BigInt))),stress=sub(neg(sum),I(221,200)),o=old.geometry.find(x=>x.id===r.id&&x.typ===typ),scale=10n**80n;
 assert(sum[0]*scale>=BigInt(o.E[0])*S&&sum[1]*scale<=BigInt(o.E[1])*S,'nested interval');assert(margin[0]>0n&&ang===o.angle&&shell.length===o.degree,'angular');assert(typ==='triangle'?stress[0]>0n:stress[1]<0n,'stress');
 // Whole shell membership by explicit lattice multiplication, no adjugate test.
 let ambient=new Set,hit=new Set;for(let i=-2*n;i<=2*n;i++)for(let j=-2*n;j<=2*n;j++){if(q(i,j)===n)ambient.add(i+','+j);let u=a*i+b*j,v=c*i+d*j;if(q(u,v)===n)hit.add(u+','+v)}
 let zold=old.shell.find(x=>x.id===r.id&&x.typ===typ);assert(ambient.size===zold.ambientCount&&hit.size===zold.hitCount&&[...hit].every(x=>ambient.has(x)),'annulus');
 out.push({id:r.id,typ,cosets:cosets.size,pd:pd.map(String),degree:shell.length,angle:ang,ambient:ambient.size,hits:hit.size,E:sum.map(String),margin:margin.map(String),stress:stress.map(String),hist})
}
return {scale:String(S),rows:out}
}