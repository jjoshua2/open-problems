function solve(){
const S=10n**40n,Y=10n**24n,T=10n**12n;
const fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b);
function isqrt(n){if(n<0n)throw Error('sqrt');if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let z=(x+n/x)/2n;if(z>=x)return x;x=z}}
function ri(l,h){let a=isqrt(l*S),b=isqrt(h*S);return[a,b*b===h*S?b:b+1n]}
function d(y){let l=S,h=S;for(let a of[0n,4n*S]){let [x,z]=ri(y+a,y+a);l-=ce(S*S,x);h-=fl(S*S,z)}return[l,h]}
let lo=Y,hi=4n*Y,initial=[d(lo*S/Y),d(hi*S/Y)],n=0;if(initial[0][1]>=0n||initial[1][0]<=0n)throw Error('sign');
while(hi-lo>1n){let m=(lo+hi)/2n,z=d(m*S/Y);if(z[1]<0n)lo=m;else if(z[0]>0n)hi=m;else throw Error('ambiguity');if(++n>90)throw Error('cap')}
let yl=lo*S/Y,yh=hi*S/Y,el=-4n*S+yl,eh=-4n*S+yh,roots=[];
for(let a of[0n,4n*S]){let [x,z]=ri(yl+a,yh+a);el-=2n*z;eh-=2n*x;roots.push([x,z])}
let l=fl(el*T,S),h=ce(eh*T,S),L=-10291999438226n,U=-10291988626865n,gain=l+10240000000000n,gap=[l-U,h-L],density=ri(yl,yh).map((x,i)=>i?ce(x,4n):fl(x,4n));if(gain<100000000000n||h-l>100n)throw Error('gate');
const out={S,Y,initial,n,y:[lo,hi],derivatives:[d(yl),d(yh)],roots,energy:[el,eh],ticks:[l,h],physical:[L,U],gap,gapWidth:gap[1]-gap[0],gain,classWidth:h-l,perSpinStaggeredDensityAmplitude:density,controls:{free:"-8",localized:"-8",prior:"-10.24"}};
return JSON.parse(JSON.stringify(out,(_,v)=>typeof v==='bigint'?String(v):v))}

console.log(JSON.stringify(solve(),null,2));
