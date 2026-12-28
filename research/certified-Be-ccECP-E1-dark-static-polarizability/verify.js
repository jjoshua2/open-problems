function receipt(){const P=10n**18n,ceil=(a,b)=>(a+b-1n)/b,floor=(a,b)=>a/b;let F=1n,E=1n;for(let n=1n;n<=20n;n++){F*=n;E=E*n+1n} // sum 1/k! exact lower E/F
const C=1266391859014478n,A=2487403700772570n; // C/1e14, A/1e15 
const sup=ceil(10n*C*F*P,A*E),m1=P+ceil(2n*sup,9n);
const opt=85497938166n,gap=40034938166n,D=10n**12n,sep=500231192n,alpha=ceil(2n*m1*D*D,opt*opt),control=ceil(2n*m1*D*D,gap*gap),ratio=floor(opt*opt*P,gap*gap);
return Object.fromEntries(Object.entries({F,E,sup,m1,opt,gap,sep,alpha,control,ratio}).map(([k,v])=>[k,String(v)]))}

const x=receipt(),P=10n**18n;if(BigInt(x.alpha)>=400n*P||BigInt(x.ratio)<4n*P||BigInt(x.sep)<=0n)throw Error('gates');console.log(JSON.stringify(x,null,2));
