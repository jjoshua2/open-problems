function solve(prior,W){
 const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a},r=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let g=gcd(a,b);if(b<0n)g=-g;return[a/g,b/g]},A=([a,b],[c,d])=>r(a*d+b*c,b*d),S=(x,[a,b])=>A(x,[-a,b]),M=([a,b],[c,d])=>r(a*c,b*d),D=([a,b],[c,d])=>r(a*d,b*c),lt=([a,b],[c,d])=>a*d<b*c,z=r(0),one=r(1),p=x=>{x=String(x);if(x.includes('/'))return r(...x.split('/'));let [a,b='']=x.split('.');return r(BigInt(a+b),10n**BigInt(b.length))},str=x=>x.join('/'),assert=(x,s)=>{if(!x)throw Error(s)};
 const sc=10n**85n,fl=(a,b)=>a<0n?-((-a+b-1n)/b):a/b,ce=(a,b)=>-fl(-a,b),I=(a,b=1n)=>[fl(BigInt(a)*sc,BigInt(b)),ce(BigInt(a)*sc,BigInt(b))],ad=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],su=(a,b)=>ad(a,neg(b)),mu=(a,b)=>{let q=a.flatMap(x=>b.map(y=>x*y));return[fl(q.reduce((x,y)=>x<y?x:y),sc),ce(q.reduce((x,y)=>x>y?x:y),sc)]},di=(a,b)=>{if(b[0]<=0n)throw Error('den');let q=a.flatMap(x=>b.map(y=>[fl(x*sc,y),ce(x*sc,y)]));return[q.reduce((x,y)=>x<y[0]?x:y[0],q[0][0]),q.reduce((x,y)=>x>y[1]?x:y[1],q[0][1])]},rt=x=>{let t=1n<<BigInt(Math.ceil(x.toString(2).length/2)+1);while(true){let y=(t+x/t)/2n;if(y>=t)return t;t=y}},sqrt=a=>[rt(a[0]*sc),rt(a[1]*sc)+1n],convert=x=>I(...x),floor15=x=>r(fl(x[0]*10n**15n,x[1]),10n**15n),ceil15=x=>r(ce(x[0]*10n**15n,x[1]),10n**15n);
 function atan(k){let a=I(0),K=BigInt(k);for(let j=0;j<130;j++){let t=I(1n,BigInt(2*j+1)*K**BigInt(2*j+1));a=ad(a,j%2?neg(t):t)}return[a[0],a[1]+I(1n,261n*K**261n)[1]]}
 let pi=su(mu(I(16),atan(5)),mu(I(4),atan(239))),root=sqrt(pi);
 function norm(P,beta){
 let c=Array(2*P.length-1).fill(z);for(let i=0;i<P.length;i++)for(let j=0;j<P.length;j++)c[i+j]=A(c[i+j],M(P[i],P[j]));
 let b=convert(beta),mom=[di(I(1),mu(I(2),b)),di(root,mu(I(4),mu(b,sqrt(b))))];
 for(let k=2;k<c.length;k++)mom[k]=di(mu(I(k),mom[k-2]),mu(I(2),b));
 return c.reduce((s,x,i)=>ad(s,mu(convert(x),mom[i])),I(0))
 }
 function angular(w,P,err){
 let denominator=norm(P,D(w,r(2))),numerator=norm(P,w),ratio=di(numerator,denominator),v=su(I(1),ratio),e=convert(err);
 return [floor15(r(v[0]-e[1],sc)),ceil15(r(v[1]+e[1],sc))]
 }
 function log(x){if(x[0]===x[1])return I(0);if(lt(x,one))return neg(log(D(one,x)));let t=convert(D(S(x,one),A(x,one))),t2=mu(t,t),sum=I(0),v=t;
 for(let i=0;i<480;i++){sum=ad(sum,di(mu(I(2),v),I(2*i+1)));v=mu(v,t2)}
 let tail=di(mu(I(2),v),mu(I(961),su(I(1),t2)));return[sum[0],sum[1]+tail[1]]
 }
 let rows=prior.map(x=>({id:x.id,omega:x.omega,prob:x.obtuse.map(p),origin:'prior audited angular'}));
 let t=W.at(-1),U=p(t.hi),L=p(t.lo),gap=S(r(2),U),err=sqrt(convert(D(S(U,L),gap))),e=r(err[1],sc);
 let P=t.p.map(p);rows.push({id:'QDot2D/harmonic_2_O_1_1_w0.5',omega:'1/2',prob:angular(r(1,2),P,e),origin:'fresh radial Temple',fidelityError:str(ceil15(e))});
 rows.push({id:'QDot2D/harmonic_2_O_1_1_w1',omega:'1/1',prob:angular(one,[one,one],z),origin:'known positive analytic radial'});
 let out=[];
 for(let a of rows){let x=a.prob[0],y=S(one,x);assert(lt(r(1,2),x),'positive direction');let kl=ad(mu(convert(x),log(M(r(2),x))),mu(convert(y),log(M(r(2),y)))),pin=M(r(2),M(S(x,r(1,2)),S(x,r(1,2)))),klo=floor15(r(kl[0],sc)),pilo=floor15(pin);assert(lt(z,klo)&&lt(pilo,klo),'KL gain');out.push({...a,prob:a.prob.map(str),entropyNatsLower:str(klo),pinskerLower:str(pilo),entropyBitsLower:str(floor15(r(di(kl,log(r(2)))[0],sc)))})}
 assert(log(one)[0]===0n&&log(one)[1]===0n,'free control');return {rows:out,freeEntropy:'0/1',controlMixed:'rho=(|00><00|+|11><11|)/2 has measured MI ln2, separable; pure-state entropy interpretation fails'}
}