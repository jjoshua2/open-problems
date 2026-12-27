function thermal(){
const S=10n**96n,U=-10436810487520n,L=[-11103864104744n,-10867726304291n,-10172757281178n,-9166716211707n,-8000000000000n],D=[4900n,3136n,784n,64n,1n,0n],g=D.slice(0,5).map((a,i)=>a-D[i+1]),T=10n**12n,up=(a,b)=>(a+b-1n)/b,min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;
function mult(a,b){return [a[0]*b[0]/S,up(a[1]*b[1],S)]}
function expNeg(n,d){if(n<0n||d<=0n)throw Error('exp domain');if(n===0n)return [S,S];let k=0;while(8n*n>d){d*=2n;k++}let x=[n*S/d,up(n*S,d)],term=[S,S],sum=[S,S];for(let j=1n;j<=64n;j++){term=mult(term,x);term=[term[0]/j,up(term[1],j)];sum=[sum[0]+term[0],sum[1]+term[1]]}let t=mult(term,x);let rem=up(t[1],65n);sum[1]+=2n*rem; // exp(x) remaining ratio ≤1/528, 2× next safe
let y=[S*S/sum[1],up(S*S,sum[0])];for(let i=0;i<k;i++)y=mult(y,y);return y}
function expSigned(n,d){if(n>=0n)return expNeg(n,d);let t=expNeg(-n,d);if(!t[0])throw Error('overflow lower exp');return [S*S/t[1],up(S*S,t[0])]}
function pow(a,k){let x=[S,S];for(let i=0;i<k;i++)x=mult(x,a);return x}
function ratioU(num,den){if(den<=0n)throw Error('den');return min(S,up(num*S,den))}
function logis(num,den){return ratioU(num,num+den)}
function fmt(a){let x=up(a*10n**12n,S);return (x/10n**12n)+'.'+String(x%10n**12n).padStart(12,'0')}
let trD=D.slice(0,5).map((a,s)=>a*BigInt(16-s*s)/8n),dm=trD.map((a,i)=>a-(trD[i+1]||0n));if(g.reduce((a,b)=>a+b,0n)!==4900n||dm.reduce((a,b)=>a+b,0n)!==9800n)throw Error('census');
function one(tn,td,m){let osc=expNeg(td,4n*tn),p=[S-osc[1],S-osc[0]],p7=pow(p,7),p8=pow(p,8);if(!p7[0]||!p8[0])throw Error('osc lower');let e=L.map(x=>expNeg(max(0n,x-U)*td,T*tn));let n=0n;for(let s=m;s<5;s++)n+=g[s]*e[s][1]; // numerator relative to e^-beta U Zosc scaled S
let simple=ratioU(D[m]*e[m][1],p8[0]),global=ratioU(D[0]*e[m][1],p8[0]);
let sameRank=logis(D[m]*e[m][1],p7[0]),ground=logis(n,p7[0]); // low-sector ground ladder ratio Zuniform/Zosc=(1-e)^7
let ent=0n;for(let s=0;s<m;s++){let num=(8n*dm[s]-8n*g[s])*T-U*g[s];let e=expSigned(num*td,g[s]*T*tn);ent+=g[s]*e[0]}let jensen=logis(n,ent),best=min(ground,jensen);
return {T:tn+'/'+td,m,osc:osc.map(String),p7:p7.map(String),numerator:String(n),jensenDen:String(ent),generic:fmt(global),sectorRank:fmt(simple),sameRank:fmt(sameRank),ground:fmt(ground),jensen:fmt(jensen),best:fmt(best),exact:[global,simple,sameRank,ground,jensen,best].map(String)}}
let grid=[[1,100],[1,50],[1,40],[3,100],[1,25],[1,20],[3,40],[1,10],[1,8],[3,20],[1,5],[1,4],[3,10],[2,5],[1,2],[1,1],[2,1],[5,1],[10,1],[100,1]];let rows=grid.flatMap(([a,b])=>[2,3,4].map(m=>one(BigInt(a),BigInt(b),m)));
let thresholds=[];for(let m of [2,3,4]){let a=1,b=10000;while(a+1<b){let mid=Math.floor((a+b)/2),r=one(BigInt(mid),10000n,m);if(BigInt(r.exact[3])*10n<=S)a=mid;else b=mid}let pass=one(BigInt(a),10000n,m),fail=one(BigInt(b),10000n,m);if(BigInt(pass.exact[3])*10n>S||BigInt(fail.exact[3])*10n<=S)throw Error('threshold');thresholds.push({m,pass,fail})}
for(let [m,a,b]of [[2,1,40],[3,1,10]])if(BigInt(one(BigInt(a),BigInt(b),m).exact[5])*10n>S)throw Error('predecl gate');
let hot=[];for(let m of [3,4]){let low=1,high=10000;while(low+1<high){let mid=Math.floor((low+high)/2),r=one(BigInt(mid),100n,m);if(BigInt(r.exact[4])*10n<=S)high=mid;else low=mid}let pass=one(BigInt(high),100n,m),fail=one(BigInt(low),100n,m);if(BigInt(pass.exact[4])*10n>S||BigInt(fail.exact[4])*10n<=S)throw Error('hot threshold');hot.push({m,pass,fail})}for(let m of [2,3,4])for(let s=0;s<m;s++)for(let r=m;r<5;r++)if((8n*dm[s]-8n*g[s])*T<=L[r]*g[s])throw Error('hot monotonic ratio');return {scale:String(S),multiplicity:g.map(String),Dtrace:dm.map(String),rows,thresholds,hot,hotM2Limit:'784/4900'}
}