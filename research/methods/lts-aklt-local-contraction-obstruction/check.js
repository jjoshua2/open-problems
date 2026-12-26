function check(){
 const g=(a,b)=>{while(b){let t=a%b;a=b;b=t}return a<0n?-a:a},q=(a,b=1)=>{a=BigInt(a);b=BigInt(b);let d=g(a,b);return[a/d,b/d]},A=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),N=a=>q(-a[0],a[1]),S=(a,b)=>A(a,N(b)),M=(a,b)=>q(a[0]*b[0],a[1]*b[1]),D=(a,b)=>q(a[0]*b[1],a[1]*b[0]),str=x=>x.join("/"),sum=x=>x.reduce(A,q(0)),df=n=>{let s=1n;for(let j=n;j>0;j-=2)s*=BigInt(j);return s},moment=(a,b,c)=>a%2||b%2||c%2?q(0):q(df(a-1)*df(b-1)*df(c-1),df(a+b+c+1));
 const f=[1,1,-1,-1],base=(a,b,c)=>sum(f.map((v,i)=>M(q(v),moment(a,b,c+i)))),Z=base(0,0,0),meanZ=D(base(0,0,1),Z),varX=D(base(2,0,0),Z),mixed=D(base(2,0,1),Z);
 // |x| times z^even moment: x marginal uniform, E(z²|x)=(1−x²)/2
 let absX=q(1,2),absXZ2=M(q(1,2),S(q(1,2),q(1,4))),TV=D(S(absX,absXZ2),Z);
 let Zpair=S(q(1),M(meanZ,meanZ)),v=D(S(varX,M(meanZ,mixed)),Zpair),cov=D(M(varX,varX),Zpair),corr=D(cov,v);
 if(str(TV)!=="9/16"||str(corr)!=="7/17")throw Error("exact");
 return {Z:str(Z),meanZ:str(meanZ),baseX2:str(varX),baseX2Z:str(mixed),absX:str(absX),absXZ2:str(absXZ2),TV:str(TV),degreeTV:str(M(q(4),TV)),Zpair:str(Zpair),pairX2:str(v),pairXY:str(cov),corr:str(corr),degreeCorr:str(M(q(4),corr))};
}