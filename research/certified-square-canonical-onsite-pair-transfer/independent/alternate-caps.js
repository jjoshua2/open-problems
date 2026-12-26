function alternateCaps(rows){const Q=10n**9n,S=10n**12n;let checked=0,strict=0,low=0;
for(let z of rows){let L=z.L,V=BigInt(L)**2n,[pn,pd]=z.p.split('/').map(BigInt),[tn,td]=z.T.split('/').map(BigInt),p=V*pn/pd;if(V*pn%pd)throw Error('compatibility');let base=(S*p*(V-p+1n)+V*V-1n)/(V*V);if(base!==BigInt(z.baseline))throw Error('baseline');let best=base,win=0n,check=BigInt(z.cap);
for(let r=1;r<=Math.min(64,L/2-1);r++){let h=0n;for(let m=r;m<L/2;m++)h+=Q/BigInt(m);let r2=BigInt(r*r), c=V-2n*p+2n;if(c<0n)c=0n;function f(y){ // scale by 10 td r² Q V³ S²
return tn*(4n*h*r2+Q)*y*y*V**3n-(10n*td*r2*Q*V+tn*p*Q)*y*S*V*V-10n*td*r2*Q*c*p*S*S;}
if(f(check-1n)>=0n)throw Error('smaller endpoint available');if(f(check)>=0n&&check<base&&win===0n)win=BigInt(r);}
if(check!==base&&win!==BigInt(z.r))throw Error('winning r');if(check===base&&z.r!==0)throw Error('baseline r');if(z.strict!==(check<base))throw Error('strict');if(check<base){strict++;if(100n*tn<545n*td)low++;}checked++;}
return {checked,strict,low,nonwins:checked-strict};}
module.exports=alternateCaps;
