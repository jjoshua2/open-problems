function exactBe(inputs,only){
const S=10n**60n,M=1000000n,fl=(a,b)=>{if(b<=0n)throw Error("den");return a>=0n?a/b:-((-a+b-1n)/b)},ce=(a,b)=>-fl(-a,b),I=(a,b=1n)=>[fl(a*S,b),ce(a*S,b)],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[1],a[1]-b[0]],mul=(a,b)=>{let x=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((a,b)=>a<b?-1:a>b?1:0);return[fl(x[0],S),ce(x[3],S)]},scale=(a,s)=>s>=0n?[a[0]*s,a[1]*s]:[a[1]*s,a[0]*s],div=(a,b)=>{if(b[0]<=0n)throw Error("norm");return mul(a,[fl(S*S,b[1]),ce(S*S,b[0])])};
function root(n){if(n<0n)throw Error("root");if(n<2n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let b=(a+n/a)/2n;if(b>=a)return a;a=b}}
function sqrt(n,d){if(n<0n||d<=0n)throw Error("sqrt");let x=root(n*S*S/d);return[x,x*x*d===n*S*S?x:x+1n]}
function atan(q,N){let z=[0n,0n];for(let k=0;k<N;k++){let t=I(1n,BigInt(2*k+1)*q**BigInt(2*k+1));z=k%2?sub(z,t):add(z,t)}let rem=I(1n,BigInt(2*N+1)*q**BigInt(2*N+1));return N%2?[z[0]-rem[1],z[1]]:[z[0],z[1]+rem[1]]}
const pi=sub(scale(atan(5n,100),16n),scale(atan(239n,50),4n)),pairs=[[0,0],[0,1],[0,2],[0,3],[1,1],[1,2],[1,3],[2,2],[2,3],[3,3]],P=[[0,1,2,3],[1,0,2,3],[0,1,3,2],[1,0,3,2]],sg=[1n,-1n,-1n,1n];
function un(a){let r=Array(16);for(let k=0;k<10;k++){let [i,j]=pairs[k];r[4*i+j]=r[4*j+i]=a[k]}return r}
function perm(a,p){return Array.from({length:16},(_,i)=>a[4*p[i>>2]+p[i&3]])}
function det3(a){return a[0]*(a[4]*a[8]-a[5]*a[7])-a[1]*(a[3]*a[8]-a[5]*a[6])+a[2]*(a[3]*a[7]-a[4]*a[6])}
function adj(a){let J=Array(16);for(let i=0;i<4;i++)for(let j=0;j<4;j++){let m=[];for(let r=0;r<4;r++)if(r!==j)for(let c=0;c<4;c++)if(c!==i)m.push(a[4*r+c]);J[4*i+j]=((i+j)%2?-1n:1n)*det3(m)}
let det=a[0]*J[0]+a[1]*J[4]+a[2]*J[8]+a[3]*J[12];if(a[0]<=0n||a[0]*a[5]-a[1]*a[4]<=0n||J[15]<=0n||det<=0n)throw Error("SPD");
for(let i=0;i<4;i++)for(let j=0;j<4;j++){let v=0n;for(let k=0;k<4;k++)v+=a[4*i+k]*J[4*k+j];if(v!==(i===j?det:0n))throw Error("adj check")}return {J,det}}
function primitive(a,b){let c=a.map((x,i)=>x+b[i]),{J,det}=adj(c),G=sqrt(M**12n,det**3n),trace=0n;for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let k=0;k<4;k++)trace+=a[4*i+j]*J[4*j+k]*b[4*k+i];let E=I(3n*trace,M*det);
for(let i=0;i<4;i++){let q=J[4*i+i],lo=sqrt(det*S,M*q*pi[1])[0],hi=sqrt(det*S,M*q*pi[0])[1];E=add(E,scale([lo,hi],-8n))}
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){let q=J[4*i+i]+J[4*j+j]-2n*J[4*i+j],lo=sqrt(det*S,M*q*pi[1])[0],hi=sqrt(det*S,M*q*pi[0])[1];E=add(E,scale([lo,hi],2n))}
return {G,H:mul(G,E)}}
let results=[],prefix=[],cache=new Map;
for(let mode of (only?[only]:["paired","single"])){let group=[inputs.find(x=>x.label==="seed474"),...inputs.filter(x=>x.label.startsWith(mode))],last=group.at(-1),basis=last.basis.map(a=>un(a.map(BigInt))),n=basis.length,permB=basis.map(a=>P.map(p=>perm(a,p))),GG=Array.from({length:n},()=>Array(n)),HH=Array.from({length:n},()=>Array(n));for(let a of basis)adj(a);
let primCount=0;
for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let key=last.basis[i].join(",")+"|"+last.basis[j].join(","),v=cache.get(key);if(!v){let G=[0n,0n],H=[0n,0n];for(let k=0;k<4;k++){let x=primitive(basis[i],permB[j][k]);G=add(G,scale(x.G,sg[k]));H=add(H,scale(x.H,sg[k]));primCount++}v={G,H};cache.set(key,v)}GG[i][j]=GG[j][i]=v.G;HH[i][j]=HH[j][i]=v.H}
for(let x of group){let sz=x.basis.length;if(x.scale!==1000000||x.q.length!==sz||JSON.stringify(x.basis)!==JSON.stringify(last.basis.slice(0,sz)))throw Error("prefix");let q=x.q.map(BigInt),G=[0n,0n],H=[0n,0n];for(let i=0;i<sz;i++)for(let j=0;j<=i;j++){let w=q[i]*q[j]*BigInt(i===j?1:2);G=add(G,scale(GG[i][j],w));H=add(H,scale(HH[i][j],w))}let E=div(H,G),ticks=[fl(E[0]*10n**12n,S),ce(E[1]*10n**12n,S)].map(String),coupled=x.basis.filter(a=>[1,3,5,8].some(j=>BigInt(a[j])!==0n)).length;results.push({label:x.label,basis:sz,coupled,G:G.map(String),H:H.map(String),E:E.map(String),ticks});if(typeof notify==="function")notify({label:x.label,ticks,coupled})}
prefix.push({mode,n,primitiveCount:primCount,prefixChecked:group.length});
}
let by=Object.fromEntries(results.map(x=>[x.label,x])),diffs=[];
function difference(a,b){let E=by[a].E.map(BigInt),F=by[b].E.map(BigInt);return[String(fl((E[0]-F[1])*10n**12n,S)),String(ce((E[1]-F[0])*10n**12n,S))]}
if(!only)diffs.push({rank:490,pairedMinusSingle12:difference("paired490","single490")});
let best=results.reduce((a,b)=>BigInt(a.ticks[1])<BigInt(b.ticks[1])?a:b);if(by.seed474.ticks[1]!=="-14664267495756")throw Error("seed anchor");return{precision:60,pi:pi.map(String),prefix,results,diffs,best:best.label,improvement12:difference("seed474",best.label),allGains12:Object.fromEntries(results.map(x=>[x.label,difference("seed474",x.label)])),target12:"-14667290000000",fallback12:"-14664576746181"}
}

if(typeof require==='function'&&require.main===module){const fs=require('fs');console.log(JSON.stringify(exactBe(JSON.parse(fs.readFileSync(process.argv[2],'utf8')),process.argv[3]),null,2))}
