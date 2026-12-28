function alt(){
let P=10n**42n,D=10n**12n,ce=(a,b)=>(a+b-1n)/b,F=1n,E=0n,f=1n;for(let k=1n;k<=32n;k++)F*=k;for(let k=0n;k<=32n;k++){if(k)f*=k;E+=F/f}
let a=1583969n,b=1077297n,c=1592891n,p=3315069n,q=4403025n,S0=6428631n,S1=14195491n;if(!(a<c&&b<c&&S1>=p+q&&S0+S1<3n*(p+q)&&5936017n>c))throw Error('sign');
let w0=ce(4n*F*F*P*(p*(c-a)*b*b+q*(c-b)*a*a),a*a*b*b*E*E),vp=ce(F*P*(p*b+q*a),a*b*E),w2=ce(2n*vp,5n),m1simple=P+ce(2n*(w0>w2?w0:w2),3n),m1=1596073650326n*10n**30n, U=-808768295698n, pole=-779283000000n,singlet=-719354000000n,prior=-734354000000n,g=pole-U,d=singlet-U,old=prior-U,alpha=ce(2n*m1*D*D,d*d),generic=ce(2n*m1*D*D,g*g),ratio=d*d*P/(g*g),simple=ce(2n*m1simple*D*D,d*d),oldP=ce(2n*m1*D*D,old*old);
if(alpha>=500n*P||ratio<2n*P||simple>=500n*P||oldP<=500n*P)throw Error('gates');
return Object.fromEntries(Object.entries({F,E,w0,w1:0n,w2,vp,m1simple,m1,g,d,old,alpha,generic,ratio,simple,oldP}).map(([k,v])=>[k,String(v)]))
}