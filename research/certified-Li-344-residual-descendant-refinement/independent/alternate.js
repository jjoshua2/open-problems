function audit(inputs,prior,author){
const S=10n**70n,M=1000000n,ck=(x,m)=>{if(!x)throw Error(m)},F=(a,b)=>{ck(b>0n,"den");return a>=0n?a/b:-((-a+b-1n)/b)},C=(a,b)=>-F(-a,b),plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],times=(a,k)=>k>=0n?[a[0]*k,a[1]*k]:[a[1]*k,a[0]*k],rat=(a,b)=>[F(a*S,b),C(a*S,b)],quot=(a,b)=>{ck(b[0]>0n,"norm positivity");let p=[F(a[0]*S,b[0]),F(a[0]*S,b[1]),F(a[1]*S,b[0]),F(a[1]*S,b[1])],q=[C(a[0]*S,b[0]),C(a[0]*S,b[1]),C(a[1]*S,b[0]),C(a[1]*S,b[1])];return[p.reduce((x,y)=>x<y?x:y),q.reduce((x,y)=>x>y?x:y)]};
function root(a){ck(a>=0n,"root");if(a<2n)return a;let x=1n<<BigInt((a.toString(2).length+1)>>1);for(;;){let y=(x+a/x)>>1n;if(y>=x)return x;x=y}}
function sqrt(a,b){let x=root(a*S*S/b);return[x,x*x*b===a*S*S?x:x+1n]}
function atan(q,n){let z=[0n,0n];for(let k=0;k<n;k++)z=plus(z,times(rat(1n,BigInt(2*k+1)*q**BigInt(2*k+1)),(-1n)**BigInt(k)));let t=rat(1n,BigInt(2*n+1)*q**BigInt(2*n+1));return plus(z,n%2?[-t[1],0n]:[0n,t[1]])}
const pi=times(plus(atan(2n,150),atan(3n,100)),4n),ps=[[0,0],[0,1],[0,2],[1,1],[1,2],[2,2]],P=[[0,1,2],[1,0,2]],sign=[1n,-1n];
function expand(a){let z=Array.from({length:3},()=>Array(3));for(let [k,[i,j]]of ps.entries())z[i][j]=z[j][i]=BigInt(a[k]);return z}
function perm(a,p){return p.map(i=>p.map(j=>a[i][j]))}
function inverse(a){let R=a.map((r,i)=>r.concat(Array.from({length:3},(_,j)=>BigInt(i===j)))),d=1n,p;for(let k=0;k<3;k++){p=R[k][k];ck(p>0n,"SPD");for(let i=0;i<3;i++)if(i!==k){let x=R[i][k];for(let j=0;j<6;j++)if(j!==k){let v=p*R[i][j]-x*R[k][j];ck(v%d===0n,"GJ exact");R[i][j]=v/d}R[i][k]=0n}d=p}
let J=R.map(r=>r.slice(3));for(let i=0;i<3;i++)for(let j=0;j<3;j++){ck(R[i][j]===(i===j?d:0n),"GJ diagonal");ck(a[i].reduce((a,v,k)=>a+v*J[k][j],0n)===(i===j?d:0n),"inverse identity")}return[d,J]}
function primitive(a,b){let c=a.map((r,i)=>r.map((v,j)=>v+b[i][j])),[d,J]=inverse(c),N=sqrt(M**9n,d**3n),t=b.reduce((x,r,i)=>x+r[i],0n)*d;
for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++)t-=b[i][k]*b[k][j]*J[j][i];
let kn=3n*t,kd=M*d,H=kn>=0n?[F(kn*N[0],kd),C(kn*N[1],kd)]:[F(kn*N[1],kd),C(kn*N[0],kd)];
function V(q){ck(q>0n,"marginal");return[sqrt(M**8n*S,d*d*q*pi[1])[0],sqrt(M**8n*S,d*d*q*pi[0])[1]]}
for(let i=0;i<3;i++)H=plus(H,times(V(J[i][i]),-6n));for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)H=plus(H,times(V(J[i][i]+J[j][j]-J[i][j]-J[j][i]),2n));return{N,H}}
let seed=prior.find(x=>x.label==="cusp224"),first=inputs.find(x=>x.label==="seed224");ck(JSON.stringify(seed.basis)===JSON.stringify(first.basis)&&JSON.stringify(seed.q)===JSON.stringify(first.q),"seed exact");
let rows=[],cache=new Map,ops=0,wedgeTerms=0,pairs=0,explicitChecks=0;
for(let mode of ["cusp","mutation","union"]){let group=inputs.filter(x=>x.label.startsWith(mode)),last=group.at(-1),n=last.basis.length,bd=last.basis.map(expand),pp=bd.map(a=>P.map(p=>perm(a,p)));if(mode==="cusp")group=[first,...group];ck(JSON.stringify(last.basis.slice(0,224))===JSON.stringify(seed.basis),"seed prefix");for(let a of bd)inverse(a);
let NN=Array.from({length:n},()=>Array(n)),HH=Array.from({length:n},()=>Array(n));
for(let i=0;i<n;i++)for(let j=0;j<=i;j++){pairs++;let key=last.basis[i].join(",")+"|"+last.basis[j].join(","),v=cache.get(key);if(!v){v=P.map((p,k)=>primitive(bd[i],pp[j][k]));ops+=2;cache.set(key,v)}let N=[0n,0n],H=[0n,0n];for(let a=0;a<2;a++)for(let b=0;b<2;b++){let k=a^b,sg=sign[a]*sign[b];for(let x=0;x<3;x++)ck(P[a][P[b][x]]===P[k][x],"wedge composition");let val=v[k];N=plus(N,times(val.N,sg));H=plus(H,times(val.H,sg));wedgeTerms++;
if((i===0&&j===0)||(i===n-1&&j===n-2)){let alt=primitive(pp[i][a],pp[j][b]);ck(alt.N[0]<=val.N[1]&&alt.N[1]>=val.N[0]&&alt.H[0]<=val.H[1]&&alt.H[1]>=val.H[0],"literal4");explicitChecks++}}
NN[i][j]=[F(N[0],2n),C(N[1],2n)];HH[i][j]=[F(H[0],2n),C(H[1],2n)]}
for(let x of group){let sz=x.basis.length;ck(x.scale===1000000&&x.q.length===sz&&JSON.stringify(x.basis)===JSON.stringify(last.basis.slice(0,sz)),"rank prefix");let q=x.q.map(BigInt),N=[0n,0n],H=[0n,0n];for(let i=0;i<sz;i++)for(let j=0;j<=i;j++){let w=q[i]*q[j]*BigInt(i===j?1:2);N=plus(N,times(NN[i][j],w));H=plus(H,times(HH[i][j],w))}let E=quot(H,N),ticks=[F(E[0]*10n**12n,S),C(E[1]*10n**12n,S)].map(String),a=author.rows.find(y=>y.label===x.label);ck(JSON.stringify(ticks)===JSON.stringify(a.ticks),"ticks "+x.label);for(let [u,z]of [[N,a.N],[H,a.H],[E,a.E]])ck(u[0]<=BigInt(z[1])*10n**10n&&u[1]>=BigInt(z[0])*10n**10n,"overlap "+x.label);rows.push({label:x.label,N:N.map(String),H:H.map(String),E:E.map(String),ticks})}
}
let by=Object.fromEntries(rows.map(x=>[x.label,x])),diff=(a,b)=>{let x=by[a].E.map(BigInt),y=by[b].E.map(BigInt);return[F((x[0]-y[1])*10n**12n,S),C((x[1]-y[0])*10n**12n,S)].map(String)},gain=diff("seed224","cusp344"),diffs=[244,274,304,344].map(n=>[n,diff("mutation"+n,"cusp"+n)]),unionGain=diff("seed224","union280");ck(JSON.stringify(gain)===JSON.stringify(author.gain)&&JSON.stringify(diffs)===JSON.stringify(author.diffs)&&JSON.stringify(unionGain)===JSON.stringify(author.unionGain),"gains");
return{precision:70,pi:pi.map(String),ops,pairs,wedgeTerms,explicitChecks,rows,gain,diffs,unionGain}
}
if(typeof require!=="undefined"){const fs=require("fs"),d=process.argv[2]||".",r=f=>JSON.parse(fs.readFileSync(d+"/"+f,"utf8"));console.log(JSON.stringify(audit(r("inputs.json"),r("prior-inputs.json"),r("rows.json")),null,2))}
