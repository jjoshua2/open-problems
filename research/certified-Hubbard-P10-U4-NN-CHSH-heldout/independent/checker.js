function audit(Q,prior,A,O){
const bits=x=>Array.from({length:20},(_,i)=>i).filter(i=>x&(1<<i)),pc=x=>bits(x).length,sp=[];for(let x=0;x<1024;x++)if(pc(x)===5)sp.push(x);
const W=sp.flatMap(d=>sp.map(u=>u+1024*d)),rot=(x,r)=>((x<<r)|(x>>(10-r)))&1023,canon=w=>Math.min(...Array.from({length:10},(_,r)=>rot(w&1023,r)+1024*rot(w>>10,r))),R=[...new Set(W.map(canon))].sort((a,b)=>a-b);
if(R.length!==6352||W.length!==63504||Q.length!==R.length)throw Error('census');
const coeff=new Map(R.map((r,i)=>[r,BigInt(Q[i])])),q=new Map(W.map(w=>[w,coeff.get(canon(w))]));
const parity=(w,a,b)=>{let t=0;for(let i=Math.min(a,b)+1;i<Math.max(a,b);i++)t+=(w>>i)&1;return t%2?-1n:1n};
const h=new Map(W.map(w=>[w,4n*BigInt(pc((w>>10)&w&1023))*q.get(w)]));let links=0,seam=0,kin=0n,Dm=0n,N=0n,H=0n,HH=0n;let P=Array(10).fill(0n),C=P.slice(),XX=P.slice(),Splus=new Map;
for(let w of W){let a=q.get(w),a2=a*a;N+=a2;Dm+=BigInt(pc((w>>10)&w&1023))*a2;
for(let r=0;r<10;r++){let j=(r+1)%10;for(let s of [0,10]){let l=s+r,m=s+j;if(Boolean(w&(1<<l))===Boolean(w&(1<<m)))continue;let v=w^(1<<l)^(1<<m),b=q.get(v),sgn=parity(w,l,m);if(!b||sgn!==1n||parity(v,m,l)!==sgn)throw Error('CAR');h.set(v,h.get(v)-sgn*a);links++;if(r===9)seam++;kin-=a*b*sgn;}
let zi=((w>>r)&1)-((w>>(r+10))&1),zj=((w>>j)&1)-((w>>(j+10))&1);
if(zi&&zj){P[r]+=a2;C[r]+=BigInt(zi*zj)*a2;if(zi!==zj){let v=w^(1<<r)^(1<<(r+10));let sg=parity(w,r,r+10)*parity(v,j,j+10);v^=(1<<j)^(1<<(j+10));XX[r]+=sg*a*q.get(v);}}
if(zi===-1){let v=w^(1<<r)^(1<<(r+10));Splus.set(v,(Splus.get(v)||0n)+parity(w,r,r+10)*a);}
}}
for(let w of W){let z=h.get(w);H+=q.get(w)*z;HH+=z*z;}let V=N*HH-H*H;
for(let [k,v] of Object.entries({N,H,HH,links,seam,Dm,kin,V}))if(String(v)!==String(prior[k]))throw Error(k);
if(P.some((v,i)=>v!==P[0])||C.some(v=>v!==C[0]))throw Error('spin/translation'); 
const F=10n**44n,T=10n**12n,fl=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),ce=(n,d)=>-fl(-n,d),rat=(n,d=1n)=>[fl(n*F,d),ce(n*F,d)],prod=(a,b)=>{let z=a.flatMap(x=>b.map(y=>x*y)).sort((x,y)=>x<y?-1:x>y?1:0);return[fl(z[0],F),ce(z[3],F)]},sum=(a,b)=>[a[0]+b[0],a[1]+b[1]],div=(a,b)=>[fl(a[0]*F,b[1]),ce(a[1]*F,b[0])],sr=(n,d=1n)=>{let lo=0n,hi=1n;while(hi*hi*d<=n)hi*=2n;while(hi-lo>1n){let m=(hi+lo)/2n;if(m*m*d<=n)lo=m;else hi=m;}return [lo,lo*lo*d===n?lo:hi]},delta=sr(V*T*T*F*F,(-5831999436816n*N-H*T)**2n)[1],Bdiff=-5831999436816n*N-H*T;
if(Bdiff<=0n)throw Error('pole');
const widen=(a,e)=>[a[0]-e,a[1]+e],sq2=sr(2n*F*F),sq5=sr(5n*F*F),coef=prod(rat(2n),sq2),calc=(p,negativeC)=>{let c=div(negativeC,p);return {p,negativeC,f:sum(rat(1n,4n),prod(rat(3n,4n),c)),unconditional:prod(coef,negativeC),conditional:prod(coef,c)}};
let rows=P.map((x,i)=>({i,j:(i+1)%10,P:String(x),Z:String(C[i]),X:String(XX[i]),...calc(widen(rat(x,N),delta),widen(rat(-C[i],N),2n*delta))}));
let z=prod(sum(rat(3n),sq5),rat(1n,50n)),free={g2:z,...calc(sum(rat(1n,4n),prod(rat(4n),prod(z,z))),prod(rat(2n),z))};
const nested=(a,b)=>a[0]>=BigInt(b[0])*10n**14n&&a[1]<=BigInt(b[1])*10n**14n;
for(let i=0;i<10;i++){for(let k of ['P','Z'])if(rows[i][k]!==A.rows[i][k])throw Error(k);for(let k of ['p','negativeC','f','unconditional','conditional'])if(!nested(rows[i][k], A.rows[i][k]))throw Error(k+' nesting');}
for(let k of Object.keys(free))if(!nested(free[k],A.free[k]))throw Error('free '+k);
let oEnd=BigInt(O.rows[0].unconditional[0])*10n**14n,oCenter=BigInt(O.rows.find(x=>x.i===1&&x.j===2).unconditional[1])*10n**14n;
let contrast=oEnd-rows[0].unconditional[1];if(contrast<F/2n||rows.some(r=>r.unconditional[1]>=2n*F||r.conditional[1]>=2n*F))throw Error('gate');
return JSON.parse(JSON.stringify({scale:F,states:W.length,reps:R.length,links,seam,N,H,HH,V,Dm,kin,spinImages:Splus.size,nonzeroSpinImages:[...Splus.values()].filter(x=>x).length,spinRaiseNorm:[...Splus.values()].reduce((a,b)=>a+b*b,0n),delta,Bdiff,rows,free,contrast,oEnd,oCenter,interactingVsFree:rows[0].unconditional[0]-free.unconditional[1]},(_,x)=>typeof x==='bigint'?String(x):x))
}