const fs=require('fs'); const input=fs.readFileSync(process.argv[2],'utf8'); const run=input=>{
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};
const R=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}let g=gcd(n,d);return[n/g,d/g]},Z=R(0),A=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>R(a[0]*b[0],a[1]*b[1]),V=(a,b)=>R(a[0]*b[1],a[1]*b[0]),N=a=>[-a[0],a[1]],str=a=>a.join('/'),num=a=>Number(a[0])/Number(a[1]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1];
const fact=[1n];for(let i=1;i<80;i++)fact[i]=fact[i-1]*BigInt(i);const C=(n,k)=>fact[n]/fact[k]/fact[n-k];
const poly=(p,q)=>{let r=Array(p.length+q.length-1).fill(Z);for(let i=0;i<p.length;i++)for(let j=0;j<q.length;j++)r[i+j]=A(r[i+j],M(p[i],q[j]));return r};
const bin=(n,s=1)=>Array.from({length:n+1},(_,i)=>R(C(n,i)*BigInt(s)**BigInt(i)));
const add=(p,q)=>Array.from({length:Math.max(p.length,q.length)},(_,i)=>A(p[i]||Z,q[i]||Z));
const scl=(p,c)=>p.map(x=>M(x,c));
const leg=[[[0,R(1)]],[[1,R(1)]],[[0,R(-1,2)],[2,R(3,2)]],[[1,R(-3,2)],[3,R(5,2)]]];
const coeff=JSON.parse(input).trials[0].coefficients.map(([i,j,k,c])=>[i,2*j,k,R(...c.split('/').map(BigInt))]);
const norm=R(3451777965382951200969212793211n,3125000000000000000000000000000000n);
function project(l,terms){let Q=Array(13).fill(null).map(()=>[]);for(let[i,j,k,c]of terms){let d=i+j+k,base=poly(bin(i),bin(j,-1)),p=Array(l+1).fill(Z), // common shift x^{l+1}
temp=[];
for(let[m,lc]of leg[l])for(let h=0;h<=m;h++){let n=k+2*h+2;let diff=Array.from({length:n+1},(_,e)=>R(e%2?2n*C(n,e):0n));let ang=Array(2*(m-h)+1).fill(Z);for(let a=0;a<=m-h;a++)ang[2*a]=R(C(m-h,a));let z=poly(ang,diff);let factor=M(lc,R(BigInt(2*l+1)*C(m,h)*(-1n)**BigInt(h),2n**BigInt(m+1)*BigInt(n)));z=Array(l-m).fill(Z).concat(scl(z,factor));temp=add(temp,z)}
for(let h=0;h<l+1;h++)if((temp[h]||Z)[0]!==0n)throw Error('polynomial division');p=temp.slice(l+1);Q[d]=add(Q[d],scl(poly(base,p),c))}
return Q}
const Jcache=new Map;function J(p,q){let key=p+':'+q;if(Jcache.has(key))return Jcache.get(key);let a=Z,b=Z;for(let j=0;j<=p;j++){let c=R(C(p,j)*(-1n)**BigInt(p-j)),n=j-q+1;if(n===0)b=A(b,c);else{let pow=n>0?R(2n**BigInt(n)):R(1,2n**BigInt(-n));a=A(a,M(c,V(A(pow,R(-1)),R(n))))}}let v=[a,b];Jcache.set(key,v);return v}
function weight(Q,l){let sum=[Z,Z];for(let d=0;d<Q.length;d++)for(let e=0;e<Q.length;e++){if(!Q[d].length||!Q[e].length)continue;let c=poly(Q[d],Q[e]),q=d+e+6,fac=R(2n*fact[q-1],BigInt(2*l+1)*5n**BigInt(q));for(let p=0;p<c.length;p++){if(!c[p][0])continue;let w=M(fac,c[p]),j=J(p+2,q);sum=sum.map((v,i)=>A(v,M(w,j[i])))}}return sum.map(x=>V(x,norm))}
let log=Z;for(let j=0;j<100;j++)log=A(log,R(2,BigInt(2*j+1)*3n**BigInt(2*j+1)));let logHi=A(log,R(18,8n*201n*3n**201n)); // geometric remainder <= 2/(201*3^201)*9/8
function bounds([a,b]){return b[0]>=0n?[A(a,M(b,log)),A(a,M(b,logHi))]:[A(a,M(b,logHi)),A(a,M(b,log))]}
let raw=[];for(let l=0;l<4;l++){let Q=project(l,coeff),v=weight(Q,l);raw.push({l,poly:Q.map(r=>r.map(str)),exact:v.map(str),bounds:bounds(v).map(str)})}
let control=[];for(let l=0;l<4;l++){let Q=project(l,[[0,0,0,R(1)]]);control.push(Q.flat().map(str));if(l>0&&Q.flat().some(x=>x[0]))throw Error('product')}
const F=10n**18n;function floor(a,b){return a>=0n?a/b:-((-a+b-1n)/b)}function ceil(a,b){return -floor(-a,b)}function isqrt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2)),y;while((y=(x+n/x)>>1n)<x)x=y;return x}
const tick=(a,u=false)=>u?ceil(a[0]*F,a[1]):floor(a[0]*F,a[1]),sqlo=a=>isqrt(floor(a[0]*F*F,a[1])),squp=a=>sqlo(a)+1n;
let D=R(902274013,1000000000000n),delta=R(1277,1000000),v=raw.map(x=>x.bounds.map(y=>R(...y.split('/').map(BigInt))));let rows=[],sumLo=Z,sumHi=Z;
function event(n,b){let p=[tick(b[0]),tick(b[1],true)],direct=[p[0]-tick(D,true),p[1]+tick(D,true)].map(z=>z<0n?0n:z>F?F:z),a=sqlo(b[0])-tick(delta,true),z=squp(b[1])+tick(delta,true),amp=[a<=0n?0n:floor(a*a,F),ceil(z*z,F)];if(amp[1]>F)amp[1]=F;let best=[amp[0]>direct[0]?amp[0]:direct[0],amp[1]<direct[1]?amp[1]:direct[1]];rows.push({n,p:p.map(String),direct:direct.map(String),amp:amp.map(String),best:best.map(String)})}
for(let l=0;l<4;l++){event('l='+l,v[l]);sumLo=A(sumLo,v[l][0]);sumHi=A(sumHi,v[l][1]);event('l>='+String(l+1),[A(R(1),N(sumHi)),A(R(1),N(sumLo))])}

const L=R(-72593116857504900905025819n,25000000000000000000000000n),E=R(-10023011713786787238910874627172n,3451777965382951200969212793211n),pole=R(-2173072949337n,1000000000000n);
let eps2=V(A(E,N(L)),A(pole,N(L))),eps=squp(eps2),cos=sqlo(A(R(1),N(eps2)));let sharp=[];
for(let r of rows){let a=BigInt(r.p[0]),b=BigInt(r.p[1]);let s=sqlo(R(a,F)),t=squp(R(b,F)),c=squp(R(F-a,F)),v=floor(s*cos,F)-ceil(c*eps,F),w=t+ceil(c*eps,F),lo=v<0n?0n:floor(v*v,F),hi=w>F?F:ceil(w*w,F);let direct=[a-eps,b+eps].map(z=>z<0n?0n:z>F?F:z);lo=lo>direct[0]?lo:direct[0];hi=hi<direct[1]?hi:direct[1];sharp.push({n:r.n,lo:String(lo),hi:String(hi),direct:direct.map(String),widthRatio:Number(direct[1]-direct[0])/Number(hi-lo)})}
let pLo=R(sharp[1].lo,F),pHi=R(sharp[1].hi,F);
function logInterval(x){let k=0;while(cmp(x,R(2))>=0){x=V(x,R(2));k++}while(cmp(x,R(1))<0){x=M(x,R(2));k--}let t=V(A(x,R(-1)),A(x,R(1))),t2=M(t,t),g=t,s=Z;for(let j=0;j<100;j++){s=A(s,V(M(R(2),g),R(2*j+1)));g=M(g,t2)}let h=A(s,V(M(R(2),g),M(R(201),A(R(1),N(t2)))));return k>=0?[A(s,M(R(k),log)),A(h,M(R(k),logHi))]:[A(s,M(R(k),logHi)),A(h,M(R(k),log))]}
let entropy=M(pLo,A(A(logInterval(V(R(1),pHi))[0],A(R(1),N(pHi))),logInterval(R(3))[0]));let l2=sharp.filter((_,i)=>i%2===1).reduce((a,r,i)=>a+2n*BigInt(i+1)*BigInt(r.lo),0n);
return {raw,control,rows,log:[str(log),str(logHi)],norm:str(norm),eps2:str(eps2),eps:String(eps),cos:String(cos),sharp,entropyLower:String(tick(entropy)),l2Lower:String(l2)};

};console.log(JSON.stringify(run(input),null,2));
