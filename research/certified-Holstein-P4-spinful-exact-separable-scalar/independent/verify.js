function audit(){
const Y=10n**30n,S=10n**50n,T=10n**12n;function floor(a,b){return a>=0n?a/b:-((-a+b-1n)/b)}function ceil(a,b){return -floor(-a,b)}
function p(y){return (y+2n*Y)**4n-4n*y*Y*(y+4n*Y)**2n}
let l=Y,h=4n*Y,n=0;if(p(l)>=0n||p(h)<=0n)throw Error('bracket');while(h-l>1n){let m=(l+h)/2n;if(p(m)<0n)l=m;else h=m;n++}if(p(l)>=0n||p(h)<=0n)throw Error('end signs');
function isqrt(x){let l=0n,h=1n;while(h*h<=x)h*=2n;while(h-l>1n){let m=(l+h)/2n;if(m*m<=x)l=m;else h=m}return l}
const rt=(y)=>isqrt(y*S*S/Y);let a=rt(l),b=rt(h)+1n,c=rt(l+4n*Y),d=rt(h+4n*Y)+1n;let el=-4n*S+l*S/Y-2n*b-2n*d,eh=-4n*S+h*S/Y-2n*a-2n*c;let lo=floor(el*T,S),hi=ceil(eh*T,S);let g0=-10291999438226n,g1=-10291988626865n,gap=[lo-g1,hi-g0],gain=lo+10240000000000n;
const masks=[3,5,6,9,10,12],moves=[];for(const m of masks)for(let i=0;i<4;i++)for(const dx of [-1,1]){const j=(i+dx+4)%4;if(!(m>>i&1)||(m>>j&1))continue;let p=0;for(let k=Math.min(i,j)+1;k<Math.max(i,j);k++)p+=(m>>k)&1;moves.push([m,m^(1<<i)^(1<<j),p%2?1:-1,i,j]);}
const t=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>Math.abs(i-j)%2===1?-1:0)),t2=t.map((r,i)=>r.map((_,j)=>r.reduce((s,v,k)=>s+v*t[k][j],0)));
if(moves.length!==16||moves.filter(x=>Math.abs(x[3]-x[4])===3&&x[2]===1).length!==4)throw Error('CAR');if(lo!==-9763297828555n||hi!==-9763297828554n||gap[0]!==528690798310n||gap[1]!==528701609672n||gain<100000000000n||hi-lo>100n)throw Error('gates');
return JSON.parse(JSON.stringify({Y,S,n,root:[l,h],polynomialSigns:[p(l),p(h)],roots:[a,b,c,d],energy:[el,eh],ticks:[lo,hi],priorPhysical:[g0,g1],gap,gapWidth:gap[1]-gap[0],gain,moves,t,t2},(_,v)=>typeof v==='bigint'?v.toString():v));}
if(typeof module!=='undefined')console.log(JSON.stringify(audit(),null,2));
