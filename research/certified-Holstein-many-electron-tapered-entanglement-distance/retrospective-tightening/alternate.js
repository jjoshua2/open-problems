function tighten(rows){
const T=10n**12n,S=10n**30n,A=(n,d=1n)=>[n,d],add=(x,y)=>[x[0]*y[1]+y[0]*x[1],x[1]*y[1]],sub=(x,y)=>add(x,[-y[0],y[1]]),mul=(x,y)=>[x[0]*y[0],x[1]*y[1]],div=(x,y)=>[x[0]*y[1],x[1]*y[0]],sq=x=>mul(x,x),gt=(x,y)=>sub(x,y)[0]>0n,fmt=x=>{let a=x[0]<0n?-x[0]:x[0],b=x[1];while(b)[a,b]=[b,a%b];return [String(x[0]/a),String(x[1]/a)]},floor=x=>x[0]*T/x[1];
const check=(q,m)=>{if(!q)throw Error(m)};
function hi(n){let a=0n,b=(n+1n)*S;while(b-a>1n){let c=(a+b)/2n;if(c*c<=n*S*S)a=c;else b=c;}return A(a*a===n*S*S?a:b,S);}
let Ks=[A(4n),A(4n),A(5226252n,1000000n),A(7464102n,1000000n)],Cs=[4276n,16563n,21947n,24908n],gates=[1365n,3502n,3538n,917n];
check(gt(sq(sub(sq(Ks[2]),A(16n))),A(128n))&&gt(sq(Ks[2]),A(16n)),'AP8 kinetic');
check(gt(sq(sub(Ks[3],A(4n))),A(12n))&&gt(Ks[3],A(4n)),'P12 kinetic');
return rows.map((r,i)=>{let C=A(Cs[i],1000n),K=Ks[i],D=A(BigInt(r.D)),w=A(BigInt(r.w)),g=r.g.map(BigInt),L=r.L.map(BigInt),U=r.U.map(BigInt),sep=r.sep.map(BigInt);
let h=sub(sub(mul(w,C),K),U),guard1=sub(sq(h),mul(A(4n),mul(sq(g),mul(D,C)))),guard2=sub(mul(sq(w),C),mul(sq(g),D));
check(gt(h,A(0n))&&gt(guard1,A(0n))&&gt(guard2,A(0n)),'C guards');
let p=sub(A(1n),div(C,A(64n))),err=div(mul(mul(g,hi(BigInt(r.D))),C),A(32768n)),m=sub(mul(sub(sep,U),p),err),R=sub(add(add(K,mul(w,A(64n))),mul(mul(A(16n),g),hi(BigInt(r.D)))),L),d=div(m,R),tick=floor(d);
check(gt(m,A(0n))&&gt(d,A(gates[i],1000000n))&&gt(K,sep),'candidate');
return {tag:r.tag,K:fmt(K),C:fmt(C),linearGuard:fmt(h),quadraticGuard:fmt(guard1),monotonicGuard:fmt(guard2),sqrtDupper:fmt(hi(BigInt(r.D))),prob:fmt(p),error:fmt(err),margin:fmt(m),range:fmt(R),distance:fmt(d),tick12:String(tick),priorTick12:r.taper.distanceTicks12,gainTick12:String(tick-BigInt(r.taper.distanceTicks12)),proposedTick6:String(gates[i])};
});
}
if(typeof require==='function'&&require.main===module){console.log(JSON.stringify(tighten(JSON.parse(require('fs').readFileSync(process.argv[2],'utf8'))),null,2));}
