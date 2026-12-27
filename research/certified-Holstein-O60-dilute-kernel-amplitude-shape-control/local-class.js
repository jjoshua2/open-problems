
function diluteClassLower(s,a_int,U_num=0n,U_den=1n,g_num=1n,g_den=1n,w_num=1n,w_den=1n,AS=1000000n){
 let {n,det,C,P,nu_den}=s,dd=det*det,ccden=dd*nu_den*nu_den,trace=C.reduce((v,r,i)=>v+r[i],0n),knum=4n*P.slice(0,-1).reduce((v,r,i)=>v+r[i+1],0n),F=10n**40n,T=10n**12n;
 const fd=(a,b)=>a/b-(a<0n&&a%b?1n:0n),cd=(a,b)=>-fd(-a,b);
 function expRat(num,den){let fac=[1n],powers=[1n];for(let k=1;k<=31;k++){fac.push(fac[k-1]*BigInt(k));powers.push(powers[k-1]*den)}function p(N){let z=0n,w=1n;for(let k=0;k<=N;k++){z+=(k&1?-1n:1n)*w*(fac[N]/fac[k])*powers[N-k];w*=num}return[z,fac[N]*powers[N]]}let[a,b]=p(31),[c,d]=p(30);if(a<=0n)throw Error("exp");return[fd(a*F,b),cd(c*F,d)]}
 // For a>=.7 to g/w=1, derivative lower uses a>=.7, exp(-a²)>=exp(-1); above 1 obvious positive.
 let [ex]=expRat(g_num*g_num*w_den*w_den,g_den*g_den*w_num*w_num);
 let signDen=10n*ccden*F*w_den*g_den,signNum=14n*knum*ex*det*nu_den*nu_den*w_den*g_den+14n*w_num*trace*F*g_den-20n*g_num*trace*F*w_den;if(signNum<=0n)throw Error("outside convex");
 // a<=.7 implies 1−2a²>=.02, strong convex >=2w traceC.
 let[el,eh]=expRat(a_int*a_int,AS*AS),D=ccden*F*AS*w_den*g_den,base=2n*w_num*trace*a_int*F*g_den-2n*g_num*trace*F*AS*w_den,dl=2n*knum*a_int*el*det*nu_den*nu_den*w_den*g_den+base,du=2n*knum*a_int*eh*det*nu_den*nu_den*w_den*g_den+base,max=[dl,du].map(v=>v<0n?-v:v).reduce((a,b)=>a>b?a:b),loss=cd(max*max*w_den*ccden*T,4n*w_num*trace*D*D);
 let q=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?a_int:0n)),v=exactCoherent(s,q,U_num,U_den,g_num,g_den,w_num,w_den,AS);
 return {lower:String(BigInt(v.interval[0])-loss),control:v.interval,lossTicks:String(loss),outsideDerivativeLower:String(fd(signNum*T,signDen)),derivativeTicks:[String(fd(dl*T,D)),String(cd(du*T,D))],trace:String(trace),Knum:String(knum)}
}
