function audit(){
const N=16, pairs=[[0,3,2n],[1,2,-3n]];
function act(x,i,create){if(Boolean(x&(1<<i))===create)return null;let z=x&((1<<i)-1),s=1n;while(z){z&=z-1;s=-s}return [x^(1<<i),s]}
function P(x,create,ordered){let out=Array(N).fill(0n);for(let [i,j,c] of pairs){for(let [a,b,k] of ordered?[[i,j,c],[j,i,-c]]:[[i,j,c]]){let u=act(x,create?b:a,create);if(!u)continue;let v=act(u[0],create?a:b,create);if(!v)continue;out[v[0]]+=k*u[1]*v[1]}}return ordered?out.map(z=>{if(z%2n)throw Error("half");return z/2n}):out}
let C=0, accepts=0;
function comp(x,c1,c2){let a=P(x,c1,false),r=Array(N).fill(0n);for(let y=0;y<N;y++){let b=P(y,c2,false);for(let z=0;z<N;z++)r[z]+=a[y]*b[z]}return r}
for(let x=0;x<N;x++){
for(let c of [true,false])if(String(P(x,c,false))!==String(P(x,c,true)))throw Error("order");
let bc=pairs.reduce((s,[i,j,l])=>s+l*l*BigInt(1-+(!!(x&(1<<i)))-+(!!(x&(1<<j)))),0n),pp=comp(x,true,false),qq=comp(x,false,true);
for(let z=0;z<N;z++){if(pp[z]-qq[z]!== (x===z?bc:0n))throw Error("CAR");C++}
for(let a=0n;a<=8n;a++){if(8n*pp[x]<a*bc)throw Error("accept");accepts++}
}
let wnum=0n;let vals=[];for(let w=0n;w<=32n;w++){let a=4n*w-32n, val=5n*w-2n*(a>0n?a:0n);if(val>wnum)wnum=val;vals.push(String(val))}
if(wnum!==40n||vals[32]!=="-32"||vals[8]!=="40")throw Error("toy");
let h=0;for(let s=1;s<=5;s++)for(let t=1;t<=5;t++)for(let p=5;p<=10;p++)if(Math.abs(s-t)<p&&p<s+t){if(1-+(s<=2)-+(t<=2)<0)throw Error("high p");h++}
let vac=comp(0,true,false)[0];if(vac!==13n||2n*vac<=vac)throw Error("overlap");
return {CARmatrixEntries:C,acceptedBasisWeights:accepts,toyNumeratorsOver64:vals,maximum:"5/8 at w=1/4",binaryW1:"-1/2",highPControls:h,vacuumQ:String(vac),overlapDoubleSpending:"2b>q vacuum"};
}