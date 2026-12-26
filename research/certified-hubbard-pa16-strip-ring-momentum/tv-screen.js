function screen(){
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n},state=Array.from({length:13},()=>[]),rank=new Int16Array(4096),E=[];for(let x=0;x<4096;x++){let n=pc(x);rank[x]=state[n].length;state[n].push(x)}
for(let x=0;x<6;x++)for(let y=0;y<2;y++)E.push([2*x+y,2*((x+1)%6)+y,0]);for(let x=0;x<6;x++)E.push([2*x,2*x+1,1]);
let hops=state.map(s=>s.map(x=>{let o=[];for(let [a,b,t]of E)if((x>>a&1)!==(x>>b&1)){let i=Math.min(a,b),j=Math.max(a,b),sgn=pc(x&(((1<<j)-1)^((1<<(i+1))-1)))%2?-1:1;o.push([rank[x^(1<<i)^(1<<j)],t,-sgn])}return o})),pot=state.map(s=>s.map(x=>E.reduce((z,[a,b,t])=>z+((x>>a&1)&&(x>>b&1)?1+t:0),0)));
function rd(x,d){let a=Math.abs(x),k=Math.floor(a/d),r=a-k*d;if(!Number.isSafeInteger(x)||r<0||r>=d||!Number.isSafeInteger(r))throw Error('round');return Math.sign(x)*(k+Number(2*r>=d))}
const S=10n**12n,ce=(a,b)=>a>=0n?(a+b-1n)/b:a/b;
function trial(n,V,r4,steps){let N=state[n].length,w=new Float64Array(N),v=new Float64Array(N),a=hops[n],d=pot[n],shift=4*(24*V+32);for(let i=0;i<N;i++){let z=(i*7919+104729)>>>0;w[i]=((z^(z>>>9))%997)-498;if(!w[i])w[i]=1}
for(let k=0;k<steps;k++){let m=0;for(let i=0;i<N;i++){let z=(shift-4*V*d[i])*w[i];for(let [j,t,s]of a[i])z-=s*(t?r4:4)*w[j];v[i]=z;m=Math.max(m,Math.abs(z))}if(!m||m*1e6>2**53-1)throw Error('bound');for(let i=0;i<N;i++)v[i]=rd(v[i]*1e6,m);[w,v]=[v,w]}
let num=0n,den=0n;for(let i=0;i<N;i++){let z=4*V*d[i]*w[i];for(let[j,t,s]of a[i])z+=s*(t?r4:4)*w[j];num+=BigInt(z)*BigInt(w[i]);den+=4n*BigInt(w[i])*BigInt(w[i])}return {n,V,r4,N,steps,num:String(num),den:String(den),upper12:String(ce(num*S,den)),upper:Number(num)/Number(den)}}
let rows=[];for(let V of [1,10])for(let r4 of [0,2,4,6,8]){let local=[];for(let n=0;n<=6;n++){let z=trial(n,V,r4,V===10?1800:650);local.push(z);if(n<6){let a=BigInt(z.num)+BigInt(z.den)*BigInt(V*(24-4*n)),b=BigInt(z.den);local.push({...z,n:12-n,num:String(a),upper12:String(ce(a*S,b)),upper:Number(a)/Number(b),phFrom:n})}}
local.sort((a,b)=>a.n-b.n);let best=null;for(let a=0;a<=4;a++)for(let b=5;b<=12;b++){let p=local[a],q=local[b],pn=BigInt(p.num),pd=BigInt(p.den),qn=BigInt(q.num),qd=BigInt(q.den),f=BigInt(3*b-13)*pn*qd+BigInt(13-3*a)*qn*pd,g=BigInt(3*(b-a))*pd*qd; // local hull at13/3. per site = f/(12g) −(1−r/2)19/36.
let A=24n*f+BigInt(-19*(8-r4))*g,B=288n*g;if(best===null||A*best.B<best.A*B)best={a,b,A,B}}
rows.push({V,r4,local,best:{a:best.a,b:best.b,upper12:String(ce(best.A*S,best.B)),upper:Number(best.A)/Number(best.B),num:String(best.A),den:String(best.B)}})}return {E,rows};}
module.exports=screen;