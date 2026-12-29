function solve(){
const S=10n**30n,Y=10n**12n,D=S/Y;
function rt(n){if(n<0n)throw Error('sqrt negative');if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
const fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b);
const sqrtI=([l,u])=>{let a=rt(l*S),b=rt(u*S);return[a,b*b===u*S?b:b+1n]};
const inv=([l,u])=>[fl(S*S,u),ce(S*S,l)];
const plus=(a,b)=>[a[0]+b[0],a[1]+b[1]];
const mul=([l,u],k)=>k>=0n?[l*k,u*k]:[u*k,l*k];
const rat=(k,d)=>[fl(k*S,d),ce(k*S,d)];
const scales=([l,u],k,d)=>[fl(l*k,d),ce(u*k,d)];
const root2=sqrtI([2n*S,2n*S]);
function roots(n,yl,yu){const y=[yl*D,yu*D];if(n===6)return[[sqrtI(plus(y,[4n*S,4n*S])),1n],[sqrtI(plus(y,[S,S])),2n]];return [[sqrtI(plus(plus(y,[2n*S,2n*S]),root2)),2n],[sqrtI(plus(plus(y,[2n*S,2n*S]),mul(root2,-1n))),2n]]}
function derivative(n,y){let r=roots(n,y,y),sum=[0n,0n];for(let [root,m] of r)sum=plus(sum,scales(inv(root),m,2n));return plus(rat(BigInt(n),9n),mul(sum,-1n))}
function energy(n,yl,yu){let e=plus(rat(-9n*BigInt(n),16n),[fl(yl*D*BigInt(n),9n),ce(yu*D*BigInt(n),9n)]);for(let [root,m] of roots(n,yl,yu))e=plus(e,mul(root,-m));return e}
const rows=[];
for(let n of [6,8]){let lo=0n,hi=16n*Y,dl=derivative(n,lo),dh=derivative(n,hi);if(dl[1]>=0n||dh[0]<=0n)throw Error('bad bracket');let steps=0;while(hi-lo>1n){let m=(lo+hi)/2n,d=derivative(n,m);if(d[1]<0n)lo=m;else if(d[0]>0n)hi=m;else throw Error('ambiguous');if(++steps>60)throw Error('budget')};let e=energy(n,lo,hi),m= scales(sqrtI([lo*D,hi*D]),2n,9n);let q=[fl(e[0],D),ce(e[1],D)];if(q[1]-q[0]>10000n)throw Error('width');rows.push({n,initialDerivatives:[dl,dh],steps,lo,hi,derivatives:[derivative(n,lo),derivative(n,hi)],energy:e,energyTicks12:q,attainingDensityAmplitude:m,freeControl:energy(n,0n,0n),localizedControl:rat(-9n*BigInt(n),8n),priorFloorTicks12:n===6?-8228515625000n:-10968750000000n,priorPhysicalUTicks12:n===6?-8584287186261n:-11388161391493n,strictGapLowerTicks12:q[0]-(n===6?-8584287186261n:-11388161391493n)})}
return JSON.parse(JSON.stringify({root2,grid:Y,scale:S,rows},(_,x)=>typeof x==='bigint'?String(x):x))}

console.log(JSON.stringify(solve(),null,2));
