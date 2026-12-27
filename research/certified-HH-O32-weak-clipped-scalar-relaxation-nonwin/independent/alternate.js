function audit(scalar,stat){
const T=10n**12n,G=353553390593n,S=32,pc=x=>{let n=0;while(x){x&=x-1;n++}return n},floor=(a,b)=>a/b-(a<0n&&a%b?1n:0n),ceil=(a,b)=>-floor(-a,b),
root=n=>{let lo=0n,hi=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(hi-lo>1n){let m=(lo+hi)/2n;if(m*m<=n)lo=m;else hi=m}if(lo*lo>n||(lo+1n)**2n<=n)throw Error('sqrt');return lo};
function car(x,i,j){if(!(x&(1<<j))||x&(1<<i))return null;let sign=pc(x&((1<<j)-1))%2?-1:1;x^=1<<j;sign*=pc(x&((1<<i)-1))%2?-1:1;return[x|(1<<i),sign]}
let out=[];for(let K of [4,5,6]){let s=scalar.find(x=>x.K===K),f=stat.find(x=>x.K===K),site=new Array(S).fill(0),bond=new Array(S-1).fill(0),mult=new Array(K+1).fill(0);
for(let start=-(K-1);start<S;start++){let a=Math.max(0,start),b=Math.min(S,start+K);if(b<=a)throw Error('window');mult[b-a]++;for(let i=a;i<b;i++){site[i]++;if(i+1<b)bond[i]++}}
if(site.some(x=>x!==K)||bond.some(x=>x!==K-1)||mult[K]!==33-K||mult.slice(1,K).some(x=>x!==2))throw Error('coverage');
let scalarU=0n,staticU=0n,staticL=0n,rows=[];
for(let k=1;k<=K;k++){let R=s.rows.find(x=>x.k===k),F=f.rows.find(x=>x.k===k),mask=(1<<k)-1,B=80n*T*T*BigInt(K-1),hop=B*BigInt(K)/BigInt(K-1),basis=Array.from({length:1<<(2*k)},(_,i)=>i),prop=basis.map(x=>{let a=x&mask,b=x>>k,N=pc(a)+pc(b),D=pc(a&b),Q=k+2*D-N,neighbors=[];for(let t of [0,k])for(let j=0;j<k-1;j++)for(let e=0;e<2;e++){let r=car(x,t+j+e,t+j+1-e);if(r){if(r[1]!==1)throw Error('CAR');neighbors.push(r[0])}}let check=0;for(let j=0;j<k;j++){let n=((a>>j)&1)+((b>>j)&1);check+=(n-1)**2}if(check!==Q)throw Error('Q');return{a,b,N,D,Q,neighbors}});
let phChecks=0;for(let x of basis){let y=x^((1<<(2*k))-1),a=prop[x],b=prop[y];if(2*a.D-a.N!==2*b.D-b.N||a.Q!==b.Q||a.neighbors.length!==b.neighbors.length||a.neighbors.some(v=>!b.neighbors.includes(v^((1<<(2*k))-1))))throw Error('PH');for(let j=0;j<k;j++){let n=((a.a>>j)&1)+((a.b>>j)&1)+((b.a>>j)&1)+((b.b>>j)&1);if(n!==2)throw Error('PH n');phChecks++}}
let [u,d]=R.chosen.key.split(',').map(Number),group=basis.filter(x=>pc(prop[x].a)===u&&pc(prop[x].b)===d),index=new Map(group.map((x,i)=>[x,i])),q=R.q.map(BigInt);if(q.length!==13*group.length||q.some(x=>x<0n))throw Error('q');let N=0n,Hlo=0n,H=0n,links=0;
for(let i=0;i<group.length;i++){let x=group[i],p=prop[x];for(let j=0;j<=12;j++){let z=q[13*i+j],dg=B*BigInt(j)/2n+B*BigInt(2*p.D-p.N)/80n;N+=z*z;H+=dg*z*z;Hlo+=dg*z*z;for(let y of p.neighbors){let h=index.get(y);if(h>i){let w=2n*hop*z*q[13*h+j];H-=w;Hlo-=w;links++}}if(j<12&&p.Q){let r=root(BigInt(p.Q*(j+1))*T*T),c=2n*(B*G/(T*T))*z*q[13*i+j+1];H-=c*r;Hlo-=c*(r+1n);links++}}}
if(!N)throw Error('norm');let lo=floor(Hlo*T,B*N),up=ceil(H*T,B*N);for(let [a,b] of [[N,R.chosen.N],[H,R.chosen.H],[Hlo,R.chosen.Hlo],[lo,R.chosen.lo],[up,R.chosen.up],[links,R.chosen.links]])if(String(a)!==String(b))throw Error('scalar mismatch');
let stq=F.q.map(BigInt);if(stq.length!==basis.length||stq.some(x=>x<=0n))throw Error('static q');let sl=null,su=null,vals=new Map,scLinks=0;
for(let x of basis){let X=prop[x],z=stq[x],v=(B*BigInt(2*X.D-X.N)/80n-B*2n*G*G*BigInt(X.Q)/(T*T))*z-hop*X.neighbors.reduce((a,j)=>a+stq[j],0n);let key=pc(X.a)+','+pc(X.b),acc=vals.get(key)||[0n,0n];acc[0]+=z*v;acc[1]+=z*z;vals.set(key,acc);let r=floor(v*T,B*z);if(sl===null||r<sl)sl=r;scLinks+=X.neighbors.length}
for(let [H,N] of vals.values()){let r=ceil(H*T,B*N);if(su===null||r<su)su=r}if(String(sl)!==F.lo||String(su)!==F.up)throw Error('static mismatch');
scalarU+=BigInt(mult[k])*up;staticL+=BigInt(mult[k])*sl;staticU+=BigInt(mult[k])*su;rows.push({k,group:group.length,links,N:String(N),H:String(H),Hlo:String(Hlo),lo:String(lo),up:String(up),staticRows:basis.length,staticLinks:scLinks,staticLow:String(sl),staticUp:String(su),phChecks})}
// global offset L*(U/2 - c) exact, in tick units 32*(T/80-2G²/T). Sum local min ticks divided by K.
let offsetNum=32n*(T*T/80n-2n*G*G),den=BigInt(K)*T;
let u=ceil(scalarU*T+offsetNum*BigInt(K),den),l=floor(staticL*T+offsetNum*BigInt(K),den),v=ceil(staticU*T+offsetNum*BigInt(K),den);
let u2=ceil(scalarU,BigInt(K))+ceil(offsetNum,T),l2=floor(staticL,BigInt(K))+floor(offsetNum,T),v2=ceil(staticU,BigInt(K))+ceil(offsetNum,T);if(String(u2)!==s.comparisonUpper||String(l2)!==f.L||String(v2)!==f.U)throw Error('global mismatch '+[K,u,l,v,u2,l2,v2]+' expected '+[s.comparisonUpper,f.L,f.U]);
let incumbent=-52666432000000n,margin=incumbent-u2;if(String(margin)!==s.margin)throw Error('margin');
out.push({K,mult,rows,staticL:String(l2),staticU:String(v2),scalarU:String(u2),directCombined:[String(l),String(v),String(u)],margin:String(margin),maxStaticGain:String(u2-l2)})}
return out}
if(typeof module!=='undefined')module.exports=audit;
