function ball(trial){const gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t}return a<0n?-a:a},Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},P=s=>Q(...String(s).split('/')),A=(a,b)=>Q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),N=a=>[-a[0],a[1]],M=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),D=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n)),fact=n=>{let x=1n;for(let j=1;j<=n;j++)x*=BigInt(j);return x},sum=a=>a.reduce(A,Q(0)),conv=(a,b)=>{let c=Array(a.length+b.length-1).fill(Q(0));for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=A(c[i+j],M(a[i],b[j]));return c},add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>A(a[i]||Q(0),b[i]||Q(0))),fmt=a=>a.join('/');
if(trial.R!=='1829/1250'||trial.Za!==2||trial.Zb!==1)throw Error('actual source');let p=M(Q(2),P(trial.p)),rad=conv(trial.radial.map(P),trial.radial.map(P)),ang=conv(trial.angular.map(P),trial.angular.map(P));
function Y(k){return sum(ang.map((a,i)=>(i+k)%2?Q(0):M(a,Q(2,i+k+1))))}function X(k){let v=[];for(let i=0;i<rad.length;i++)for(let j=0;j<=k;j++){let c=k===2&&j===1?2:1;v.push(M(rad[i],M(Q(c),D(Q(fact(i+j)),pow(p,i+j+1)))))}return sum(v)}
let norm=A(M(X(2),Y(0)),N(M(X(0),Y(2))));if(fmt(norm)!==fmt(P(trial.norm)))throw Error('norm mismatch');
function polyY(k){let a=Array(ang.length+k+1).fill(Q(0));for(let i=0;i<ang.length;i++){let z=D(ang[i],Q(i+k+1));a[0]=A(a[0],z);a[i+k+1]=N(z)}return a}
let g=conv(rad,add(conv([Q(1),Q(2),Q(1)],polyY(0)),polyY(2).map(N))),S=10n**65n;
const floor=(n,d)=>{if(d<=0n)throw Error('den');let x=n/d;return n<0n&&n%d?x-1n:x},ceil=(n,d)=>-floor(-n,d);
function bound(a){return [floor(a[0]*S,a[1]),ceil(a[0]*S,a[1])]}
let vals=[];for(let j=0;j<=121;j++){let a=D(pow(p,j),Q(fact(j)));vals.push(j%2?N(a):a)}
function moment(k){let lo=0n,hi=0n;for(let j=0;j<=120;j++){let a=bound(D(vals[j],Q(k+j+1)));lo+=a[0];hi+=a[1]}// even degree Taylor is upper, next odd gives lower; using interval sum both
lo+=bound(D(vals[121],Q(k+122)))[0];return[lo,hi]}
let lo=0n,hi=0n;for(let k=0;k<g.length;k++){let z=moment(k),[a,b]=g[k];if(a>=0n){lo+=floor(a*z[0],b);hi+=ceil(a*z[1],b)}else{lo+=floor(a*z[1],b);hi+=ceil(a*z[0],b)}}
let bLo=floor(lo*norm[1],norm[0]),bHi=ceil(hi*norm[1],norm[0]);if(bLo<0n||bHi>S||bLo>=bHi)throw Error('mass');return {norm:fmt(norm),degree:g.length-1,scale:String(S),p:fmt(p),ballMassLo:String(bLo),ballMassHi:String(bHi)}
}
const fs=require('fs');console.log(JSON.stringify(ball(JSON.parse(fs.readFileSync(process.argv[2],'utf8'))[0]),null,2));