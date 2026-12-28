function calc(){let P=10n**18n,D=10n**12n,ce=(a,b)=>(a+b-1n)/b,F=1n,E=1n;for(let k=1n;k<=20n;k++){F*=k;E=E*k+1n}
let a=1583969n,b=1077297n,c=1592891n,p=3315069n,q=4403025n,S0=6428631n,S1=14195491n;
// exact coefficients scaled 1e6; a,b<c, S1>=p+q, S0 exponent>c, (S0+S1)/3<p+q.
if(!(a<c&&b<c&&S1>=p+q&&S0+S1<3n*(p+q)&&5936017n>c))throw Error('signed envelope');
let w0=ce(4n*p*(c-a)*F*F*P,a*a*E*E)+ce(4n*q*(c-b)*F*F*P,b*b*E*E),w1=0n,vp=ce(p*F*P,a*E)+ce(q*F*P,b*E),w2=ce(2n*vp,5n),wmax=w0>w2?w0:w2,m1simple=P+ce(2n*wmax,3n),m1=1596073650326n*10n**6n,g=29485295698n,d=89414295698n,old=74414295698n,alpha=ce(2n*m1*D*D,d*d),generic=ce(2n*m1*D*D,g*g),ratio=d*d*P/(g*g),simple=ce(2n*m1simple*D*D,d*d),oldP=ce(2n*m1*D*D,old*old);
return Object.fromEntries(Object.entries({F,E,w0,w1,w2,vp,m1simple,m1,g,d,old,alpha,generic,ratio,simple,oldP}).map(([k,v])=>[k,String(v)]))}

let r=calc(),P=10n**18n;if(BigInt(r.alpha)>=500n*P||BigInt(r.ratio)<2n*P||BigInt(r.simple)>=500n*P)throw Error('gates');console.log(JSON.stringify(r,null,2));
