function check(author){
const S=10n**45n, Y=10n**24n,T=10n**12n;
const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b),sgn=x=>x>0n?1:x<0n?-1:0;
function poly(t){let z=t-2n*S;return z**4n-4n*z*z*S*S+2n*S**4n}
let offs=[];for(let j=0n;j<4n;j++){let l=j*S,h=(j+1n)*S,sl=sgn(poly(l)),sh=sgn(poly(h));if(sl===sh)throw Error("quartic bracket");while(h-l>1n){let m=(h+l)/2n,s=sgn(poly(m));if(!s){l=h=m;break}if(s===sl)l=m;else if(s===sh)h=m;else throw Error('sign')}offs.push([l,h])}
function root(n){let l=0n,h=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(h-l>1n){let m=(l+h)/2n;if(m*m<=n)l=m;else h=m}return l}
function ri(l,u){let a=root(l*S),b=root(u*S);return[a,b*b===u*S?b:b+1n]}
function derivative(y){let l=floor(16n*S,9n),h=ceil(16n*S,9n);for(let [a,b] of offs){let [x,z]=ri(a+y,b+y);l-=ceil(S*S,x);h-=floor(S*S,z)}return[l,h]}
function E(l,h){let e0=-9n*S+floor(16n*l,9n),e1=-9n*S+ceil(16n*h,9n);for(let[a,b]of offs){let [x,z]=ri(a+l,b+h);e0-=2n*z;e1-=2n*x}return[e0,e1]}
let l=0n,h=8n*Y,initial=[derivative(0n),derivative(8n*S)],n=0;if(initial[0][1]>=0n||initial[1][0]<=0n)throw Error("bracket");while(h-l>1n){let m=(l+h)/2n,d=derivative(m*S/Y);if(d[1]<0n)l=m;else if(d[0]>0n)h=m;else throw Error("ambiguous");n++}
let d=[derivative(l*S/Y),derivative(h*S/Y)],e=E(l*S/Y,h*S/Y),ticks=[floor(e[0]*T,S),ceil(e[1]*T,S)];
let al=BigInt(author.out[0].y[0])*10n**9n,ah=BigInt(author.out[0].y[1])*10n**9n,ad=[derivative(al),derivative(ah)],ae=E(al,ah);if(ad[0][1]>=0n||ad[1][0]<=0n)throw Error("author root");
let aef=[BigInt(author.out[0].energy[0])*10n**9n,BigInt(author.out[0].energy[1])*10n**9n];if(ae[0]>aef[1]||ae[1]<aef[0])throw Error("raw interval disjoint");
const L=-23979930097600n,U=-22303858429643n,gap=[ticks[0]-U,ticks[1]-L],gain=floor(ticks[0]*9n+194n*T,9n);
if(ticks.toString()!==author.comparison.sep.toString()||gap.toString()!==author.comparison.gap.toString()||gain.toString()!==author.comparison.classGainFloor12)throw Error("author tick mismatch");
// literal matrix T^2 polynomial check
let N=16,M=Array.from({length:N},()=>Array(N).fill(0n));for(let i=0;i<N;i++){let j=(i+1)%N;M[i][j]=M[j][i]=(i===15?1n:-1n)}
function mm(a,b){return a.map(row=>b[0].map((_,j)=>row.reduce((v,x,k)=>v+x*b[k][j],0n)))}
let X=mm(M,M),Z=X.map((r,i)=>r.map((v,j)=>v-(i===j?2n:0n))),Z2=mm(Z,Z),Z4=mm(Z2,Z2);if(Z4.some((r,i)=>r.some((v,j)=>v-4n*Z2[i][j]+(i===j?2n:0n)!==0n)))throw Error('matrix polynomial');
let trace=a=>a.reduce((s,r,i)=>s+r[i],0n),moments=[BigInt(N),trace(X),trace(mm(X,X)),trace(mm(mm(X,X),X))];
return JSON.parse(JSON.stringify({S,Y,offsets:offs,quarticSigns:offs.map(([l,h])=>[sgn(poly(l)),sgn(poly(h))]),initial,n,y:[l,h],derivatives:d,energy:e,ticks,authorRootDerivatives:ad,authorRootEnergy:ae,moments,gap,gain,gapWidth:gap[1]-gap[0]},(_,x)=>typeof x==='bigint'?String(x):x))
}
console.log(JSON.stringify(check(JSON.parse(require('fs').readFileSync(process.argv[2],'utf8'))),null,2));
