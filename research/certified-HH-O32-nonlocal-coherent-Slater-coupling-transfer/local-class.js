
function localClassLower(s,a_int,U_num,U_den,g_num,g_den,w_num=1n,w_den=2n,AS=1000000n){
 const T=1000000000000n,F=10n**40n,fd=(a,b)=>a/b-(a<0n&&a%b?1n:0n),cd=(a,b)=>-fd(-a,b),det=s.det,dd=det*det,trace=s.C.reduce((v,r,i)=>v+r[i],0n),knum=4n*s.P.slice(0,-1).reduce((v,r,i)=>v+r[i+1],0n);
 function expRat(num,den){let fac=[1n],powers=[1n];for(let k=1;k<=31;k++){fac.push(fac[k-1]*BigInt(k));powers.push(powers[k-1]*den)}function p(N){let z=0n,w=1n;for(let k=0;k<=N;k++){z+=(k%2?-1n:1n)*w*(fac[N]/fac[k])*powers[N-k];w*=num}return[z,fac[N]*powers[N]]}let[a,b]=p(31),[c,d]=p(30);if(a<=0n)throw Error("exp");return[fd(a*F,b),cd(c*F,d)]}
 // For a>=1/2 and <=g/w derivative lower using exp(-(g/w)^2) and a>=1/2. Above g/w derivative positive directly.
 let [ex]=expRat(g_num*g_num*w_den*w_den,g_den*g_den*w_num*w_num);
 // derivative lower Ksum*exp(-g²/ω²)+w*C−2g*C.
 let signNum=knum*ex*det*w_den*g_den + w_num*trace*F*g_den -2n*g_num*trace*F*w_den,signDen=dd*F*w_den*g_den;if(signNum<=0n)throw Error("outside convex range");
 let [el,eh]=expRat(a_int*a_int,AS*AS);
 // derivative at a0: 2 Ksum a e^-a² + 2w*C*a -2g*C, common denominator det²*F*AS*w_den*g_den.
 let D=dd*F*AS*w_den*g_den,base=2n*w_num*trace*a_int*F*g_den-2n*g_num*trace*F*AS*w_den,dl=2n*knum*a_int*el*det*w_den*g_den+base,du=2n*knum*a_int*eh*det*w_den*g_den+base,max=([dl,du].map(v=>v<0n?-v:v)).reduce((a,b)=>a>b?a:b);
 // convex on [0,1/2], second derivative>=2w*C. min >= E(a0) -(maxDerivative)^2/(4w*C).
 let loss=cd(max*max*w_den*dd*T,4n*w_num*trace*D*D);
 let q=Array.from({length:s.n},(_,i)=>Array.from({length:s.n},(_,j)=>i===j?a_int:0n)),v=exactCoherent(s,q,U_num,U_den,g_num,g_den,w_num,w_den,AS),L=BigInt(v.interval[0])-loss;
 return{lower:String(L),control:v.interval,lossTicks:String(loss),outsideDerivativeLower:String(fd(signNum*T,signDen)),derivativeTicks:[String(fd(dl*T,D)),String(cd(du*T,D))],trace:String(trace),Knum:String(knum)}
}
