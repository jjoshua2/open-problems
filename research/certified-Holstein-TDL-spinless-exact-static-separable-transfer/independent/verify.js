function run(){
const S=10n**45n,P=10n**12n,F=(a,b)=>{if(b<=0n)throw Error("den");return a/b-(a<0n&&a%b?1n:0n)},C=(a,b)=>-F(-a,b),sqrt=n=>{if(n<0n)throw Error("radicand");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}},rat=(a,b)=>[F(a*S,b),C(a*S,b)],add=(x,y)=>[x[0]+y[0],x[1]+y[1]],sub=(x,y)=>[x[0]-y[1],x[1]-y[0]],m=(x,y)=>{if(x[0]<0n||y[0]<0n)throw Error("positive mul");return[F(x[0]*y[0],S),C(x[1]*y[1],S)]},div=(x,y)=>{if(x[0]<0n||y[0]<=0n)throw Error("positive div");return[F(x[0]*S,y[1]),C(x[1]*S,y[0])]},scale=(x,a,b)=>[F(x[0]*a,b),C(x[1]*a,b)],rt=x=>{let a=sqrt(x[0]*S),b=sqrt(x[1]*S);return[a,b*b===x[1]*S?b:b+1n]};
function atan(d,n){let t=[0n,0n];for(let i=0;i<n;i++){let v=rat(1n,BigInt(2*i+1)*d**BigInt(2*i+1));t=i%2?sub(t,v):add(t,v)}let v=rat(1n,BigInt(2*n+1)*d**BigInt(2*n+1));return n%2?[t[0]-v[1],t[1]]:[t[0],t[1]+v[1]]}let pi=sub(scale(atan(5n,90),16n,1n),scale(atan(239n,40),4n,1n));if(pi[0]<=3n*S)throw Error("pi");
let weakCap=4n*S/100000000n; // y=4e−8, sqrt=1/5000
let exp=[S,S],term=[S,S];for(let n=1;n<=40;n++){term=scale(term,46n,5n*BigInt(n));exp=add(exp,term)}if(exp[0]<=9600n*S)throw Error("exp lower");
let weakRecipUpper=rat(448n,115n); // 24/23 + (2/3)*(492/115) = 1344/345 =448/115
if(weakRecipUpper[1]>=4n*S)throw Error("weak derivative");
let common=div([2n*S,2n*S],pi),f0=sub(rat(-1n,16n),common),weak=[f0[0]-S/10000n,f0[1]]; // half sqrt(ycap)=1/10000
let rows=[{g:"1/2",method:"analytic reciprocal upper at y=4e-8 and sqrt bound",cap:String(weakCap),expLower:String(exp[0]),reciprocalUpper:weakRecipUpper.map(String),f0:f0.map(String),energy:weak.map(String),ticks:[String(F(weak[0]*P,S)),String(C(weak[1]*P,S))]}];
function evalFun(y,aN,aD){
let t=rat(4n*S,y+4n*S),r=[S,S],rSum=[S,S],s=m(t,rat(1n,4n)),sSum=s;
for(let n=1;n<=256;n++){let k=BigInt(n);r=m(r,m(t,rat((2n*k-1n)**2n,4n*k*k)));rSum=add(rSum,r);
if(n>=2){s=m(s,m(t,rat((2n*k-3n)*(2n*k-1n),4n*k*k)));sSum=add(sSum,s)}}
let tGap=[S-t[1],S-t[0]],rTail=div(m(r,t),tGap),sTail=div(m(s,t),tGap);
let root=rt([y+4n*S,y+4n*S]),avgInv=div([rSum[0],rSum[1]+rTail[1]],root),avgSqrt=m([S-sSum[1]-sTail[1],S-sSum[0]],root);
let derivative=sub(rat(aD,4n*aN),scale(avgInv,1n,4n)),energy=sub(add(rat(-aN,4n*aD),scale([y,y],aD,4n*aN)),scale(avgSqrt,1n,2n));
return {derivative,energy,avgSqrt,avgInv,rTail,sTail}}
for(let [g,aN,aD]of [["3/2",9n,4n],["2",4n,1n]]){let l=S,h=16n*S,dl=evalFun(l,aN,aD).derivative,dh=evalFun(h,aN,aD).derivative;if(dl[1]>=0n||dh[0]<=0n)throw Error("strong bracket");let steps=0;while(h-l>10n**20n){let mid=(l+h)/2n,z=evalFun(mid,aN,aD).derivative;if(++steps>100)throw Error("cap");if(z[1]<0n)l=mid;else if(z[0]>0n)h=mid;else throw Error("unresolved sign")}
let L=evalFun(l,aN,aD),H=evalFun(h,aN,aD);if(L.derivative[1]>=0n||H.derivative[0]<=0n)throw Error("root signs");let lo=sub(add(rat(-aN,4n*aD),scale([l,l],aD,4n*aN)),scale([H.avgSqrt[1],H.avgSqrt[1]],1n,2n))[0],hi=sub(add(rat(-aN,4n*aD),scale([h,h],aD,4n*aN)),scale([L.avgSqrt[0],L.avgSqrt[0]],1n,2n))[1];
rows.push({g,method:"256-term positive/negative binomial series, geometric tail",steps,y:[String(l),String(h)],derivLo:L.derivative.map(String),derivHi:H.derivative.map(String),rTail:L.rTail.map(String),sTail:L.sTail.map(String),energy:[String(lo),String(hi)],ticks:[String(F(lo*P,S)),String(C(hi*P,S))]})}
const old=[[-711391618670667n,10n**15n],[-97n,72n],[-17n,8n]],u=[-717437609900n,-1390043092000n,-2140975128000n],author=[[-699241851976n,-699119772367n],[-1336327053748n,-1336327036372n],[-2123048306222n,-2123048299228n]],comparisons=rows.map((x,i)=>{let [l,h]=x.ticks.map(BigInt),gain=F(l*old[i][1]-old[i][0]*P,old[i][1]);if(l<author[i][0]||h>author[i][1]||gain<1000000000n||l<=u[i])throw Error('comparison gate');return {g:x.g,classGain12:String(gain),strictGap12:String(l-u[i]),authorContains:true,material:true}});return {scale:String(S),pi:pi.map(String),rows,comparisons}}
if(typeof module!=="undefined"&&require.main===module)console.log(JSON.stringify(run(),null,2));