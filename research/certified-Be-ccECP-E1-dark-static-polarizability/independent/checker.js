function alternate(){
let S=10n**42n,T=10n**12n,ceil=(a,b)=>(a+b-1n)/b,floor=(a,b)=>a/b,F=1n;
for(let n=1n;n<=32n;n++)F*=n;
let E=0n,f=1n;for(let n=0n;n<=32n;n++){if(n)f*=n;E+=F/f}
let C=1266391859014478n,A=2487403700772570n,sup=ceil(10n*C*F*S,A*E),m1=S+ceil(2n*sup,9n),u0=-982534938166n,lt=-942500000000n,ls=-897037000000n,ut=-897537231192n,deltaT=lt-u0,deltaOpt=ls-u0,sep=ls-ut,alpha=ceil(2n*m1*T*T,deltaOpt*deltaOpt),generic=ceil(2n*m1*T*T,deltaT*deltaT),ratio=floor(deltaOpt*deltaOpt*S,deltaT*deltaT);
if(alpha>=400n*S||ratio<4n*S||sep<=0n)throw Error("gate");
return Object.fromEntries(Object.entries({F,E,sup,m1,deltaT,deltaOpt,sep,alpha,generic,ratio}).map(([k,v])=>[k,String(v)]))
}