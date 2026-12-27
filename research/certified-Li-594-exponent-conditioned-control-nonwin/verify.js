function audit(inputs){
const S=10n**60n,M=1000000n,ck=(x,m)=>{if(!x)throw Error(m)},F=(a,b)=>{ck(b>0n,"den");return a>=0n?a/b:-((-a+b-1n)/b)},C=(a,b)=>-F(-a,b),plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],times=(a,k)=>k>=0n?[a[0]*k,a[1]*k]:[a[1]*k,a[0]*k],rat=(a,b)=>[F(a*S,b),C(a*S,b)],quot=(a,b)=>{ck(b[0]>0n,"norm");let p=[F(a[0]*S,b[0]),F(a[0]*S,b[1]),F(a[1]*S,b[0]),F(a[1]*S,b[1])],q=[C(a[0]*S,b[0]),C(a[0]*S,b[1]),C(a[1]*S,b[0]),C(a[1]*S,b[1])];return[p.reduce((x,y)=>x<y?x:y),q.reduce((x,y)=>x>y?x:y)]};
function root(a){ck(a>=0n,"root");if(a<2n)return a;let x=1n<<BigInt((a.toString(2).length+1)>>1);for(;;){let y=(x+a/x)>>1n;if(y>=x)return x;x=y}}
function sqrt(a,b){let x=root(a*S*S/b);return[x,x*x*b===a*S*S?x:x+1n]}
function atan(q,n){let z=[0n,0n];for(let k=0;k<n;k++)z=plus(z,times(rat(1n,BigInt(2*k+1)*q**BigInt(2*k+1)),(-1n)**BigInt(k)));let t=rat(1n,BigInt(2*n+1)*q**BigInt(2*n+1));return plus(z,n%2?[-t[1],0n]:[0n,t[1]])}
const pi=plus(times(atan(5n,100),16n),times(atan(239n,50),-4n)),full=a=>[[a[0],a[1],a[2]],[a[1],a[3],a[4]],[a[2],a[4],a[5]]],sw=a=>[a[3],a[1],a[4],a[0],a[2],a[5]];
function adj(a){let [x,y,z,u,v,w]=a,j=[u*w-v*v,z*v-y*w,y*v-z*u,x*w-z*z,y*z-x*v,x*u-y*y],d=x*j[0]+y*j[1]+z*j[2];ck(x>0n&&j[5]>0n&&d>0n,"SPD");let A=full(a),J=full(j);for(let i=0;i<3;i++)for(let k=0;k<3;k++)ck(A[i].reduce((a,v,l)=>a+v*J[l][k],0n)===(i===k?d:0n),"adj");return[d,J]}
function primitive(a,b){let c=a.map((x,j)=>x+b[j]),[d,J]=adj(c),A=full(a),B=full(b),N=sqrt(M**9n,d**3n),t=0n;
for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++)t+=A[i][j]*J[j][k]*B[k][i];
let kn=3n*t,kd=M*d,H=kn>=0n?[F(kn*N[0],kd),C(kn*N[1],kd)]:[F(kn*N[1],kd),C(kn*N[0],kd)];
function V(q){ck(q>0n,"marginal");return[sqrt(M**8n*S,d*d*q*pi[1])[0],sqrt(M**8n*S,d*d*q*pi[0])[1]]}
for(let i=0;i<3;i++)H=plus(H,times(V(J[i][i]),-6n));for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)H=plus(H,times(V(J[i][i]+J[j][j]-J[i][j]-J[j][i]),2n));return{N,H}}
let seed=inputs.find(x=>x.label==="seed494"),rows=[],cache=new Map,ops=0,pairs=0;
for(let mode of ["cond","fixed"]){let group=inputs.filter(x=>x.label.startsWith(mode)),last=group.at(-1),n=last.basis.length,bd=last.basis.map(a=>a.map(BigInt));group=[seed,...group];ck(JSON.stringify(last.basis.slice(0,494))===JSON.stringify(seed.basis),"seed prefix");for(let a of bd)adj(a);
let NN=Array.from({length:n},()=>Array(n)),HH=Array.from({length:n},()=>Array(n));
for(let i=0;i<n;i++)for(let j=0;j<=i;j++){pairs++;let key=last.basis[i].join(",")+"|"+last.basis[j].join(","),v=cache.get(key);if(!v){let a=primitive(bd[i],bd[j]),b=primitive(bd[i],sw(bd[j]));v={N:plus(a.N,times(b.N,-1n)),H:plus(a.H,times(b.H,-1n))};ops+=2;cache.set(key,v)}NN[i][j]=v.N;HH[i][j]=v.H}
for(let x of group){let sz=x.basis.length;ck(x.scale===1000000&&x.q.length===sz&&JSON.stringify(x.basis)===JSON.stringify(last.basis.slice(0,sz)),"rank prefix");let q=x.q.map(BigInt),N=[0n,0n],H=[0n,0n];for(let i=0;i<sz;i++)for(let j=0;j<=i;j++){let w=q[i]*q[j]*BigInt(i===j?1:2);N=plus(N,times(NN[i][j],w));H=plus(H,times(HH[i][j],w))}let E=quot(H,N),ticks=[F(E[0]*10n**12n,S),C(E[1]*10n**12n,S)].map(String);rows.push({label:x.label,N:N.map(String),H:H.map(String),E:E.map(String),ticks,primary:BigInt(ticks[1])<=-7478053000000n})}
}
let by=Object.fromEntries(rows.map(x=>[x.label,x])),diff=(a,b)=>{let x=by[a].E.map(BigInt),y=by[b].E.map(BigInt);return[F((x[0]-y[1])*10n**12n,S),C((x[1]-y[0])*10n**12n,S)].map(String)},best=rows.reduce((x,y)=>BigInt(x.ticks[1])<BigInt(y.ticks[1])?x:y),gain=diff("seed494",best.label);ck(by.seed494.ticks[1]==="-7478013890311","prior anchor");return{precision:60,pi:pi.map(String),ops,pairs,rows,gain,matched:[534,564,594].map(k=>({k,gain:diff("fixed"+k,"cond"+k)})),gains:Object.fromEntries(rows.filter(x=>x.label!=="seed494").map(x=>[x.label,diff("seed494",x.label)])),fallback:BigInt(gain[0])>=20000000n,stretch:BigInt(best.ticks[1])<=-7478059000000n,primary:BigInt(best.ticks[1])<=-7478053000000n,best:best.label}
}
if(typeof require!=="undefined"){const fs=require("fs");console.log(JSON.stringify(audit(JSON.parse(fs.readFileSync(process.argv[2],"utf8"))),null,2))}
