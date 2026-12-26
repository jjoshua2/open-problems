function alternateEntropy(prior,W){
 const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a},R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("den");let g=gcd(a,b)*(b<0n?-1n:1n);return[a/g,b/g]},add=([a,b],[c,d])=>R(a*d+b*c,b*d),sub=(x,[a,b])=>add(x,[-a,b]),mul=([a,b],[c,d])=>R(a*c,b*d),div=([a,b],[c,d])=>R(a*d,b*c),cmp=([a,b],[c,d])=>a*d<c*b?-1:a*d>c*b?1:0,parse=s=>{s=String(s);if(s.includes("/"))return R(...s.split("/"));let [a,b=""]=s.split(".");return R(a+b,10n**BigInt(b.length))},S=10n**100n,F=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),C=(a,b)=>-F(-a,b),down=([a,b])=>R(F(a*S,b),S),up=([a,b])=>R(C(a*S,b),S),iFloor=([a,b],n)=>R(F(a*n,b),n),iCeil=([a,b],n)=>R(C(a*n,b),n),n15=10n**15n,str=a=>a.join("/");
 function rootFloor(n){if(n<=0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
 function sqrtR(x){if(x[0]<0n)throw Error("sqrt");let z=rootFloor(F(x[0]*S*S,x[1]));return[R(z,S),R(z+1n,S)]}
 function arctan(k){let a=R(0);for(let j=0;j<150;j++)a=add(a,R(j%2?-1:1,BigInt(2*j+1)*BigInt(k)**BigInt(2*j+1)));let b=add(a,R(1,301n*BigInt(k)**301n));return[a,b]}
 let a=arctan(5),b=arctan(239),pi=[sub(mul(R(16),a[0]),mul(R(4),b[1])),sub(mul(R(16),a[1]),mul(R(4),b[0]))];
 function norm(P,beta){let coef=Array(2*P.length-1).fill(R(0));for(let i=0;i<P.length;i++)for(let j=0;j<P.length;j++)coef[i+j]=add(coef[i+j],mul(P[i],P[j]));
 let A=R(0),B=R(0),fac=1n,pow=beta,odd=1n,op=beta;for(let m=0;2*m<coef.length;m++){if(m){fac*=BigInt(m);pow=mul(pow,beta)}A=add(A,mul(coef[2*m],div(R(fac,2),pow)));if(2*m+1<coef.length){if(m){odd*=BigInt(2*m+1);op=mul(op,beta)}B=add(B,mul(coef[2*m+1],div(R(odd,2n**BigInt(m+2)),op)))}}
 let root=[sqrtR(div(pi[0],beta))[0],sqrtR(div(pi[1],beta))[1]],v=[add(A,mul(B,root[0])),add(A,mul(B,root[1]))];if(cmp(v[0],v[1])>0)v.reverse();if(v[0][0]<=0n)throw Error("norm");return v;
 }
 function angular(P,w,err){let n=norm(P,w),d=norm(P,div(w,R(2))),u=sub(R(1),div(n[0],d[1])),l=sub(R(1),div(n[1],d[0]));return [iFloor(sub(l,err),n15),iCeil(add(u,err),n15)]}
 function logBase(x){if(cmp(x,R(1))<0||cmp(x,R(2))>0)throw Error("log base");let t=div(sub(x,R(1)),add(x,R(1))),ts=mul(t,t),v=t,L=R(0);for(let k=0;k<140;k++){L=add(L,mul(R(2,2*k+1),v));v=mul(v,ts)}return[L,add(L,div(mul(R(2,281),v),sub(R(1),ts)))]}
 let ln2=logBase(R(2));
 function log(x){let n=0;while(cmp(x,R(1))<0){x=mul(x,R(2));n--}while(cmp(x,R(2))>0){x=div(x,R(2));n++}let a=logBase(x);return n>=0?[add(a[0],mul(R(n),ln2[0])),add(a[1],mul(R(n),ln2[1]))]:[add(a[0],mul(R(n),ln2[1])),add(a[1],mul(R(n),ln2[0]))]}
 let rows=prior.map(x=>({id:x.id,prob:x.obtuse.map(parse)})),t=W.at(-1),U=parse(t.hi),L=parse(t.lo),err=sqrtR(div(sub(U,L),sub(R(2),U)))[1];rows.push({id:"QDot2D/harmonic_2_O_1_1_w0.5",prob:angular(t.p.map(parse),R(1,2),err),err:iCeil(err,n15)});rows.push({id:"QDot2D/harmonic_2_O_1_1_w1",prob:angular([R(1),R(1)],R(1),R(0))});
 let out=rows.map(x=>{let p=x.prob[0],q=sub(R(1),p),a=log(mul(R(2),p)),b=log(mul(R(2),q)),KL=add(mul(p,a[0]),mul(q,b[0])),KLhi=add(mul(p,a[1]),mul(q,b[1])),pin=mul(R(2),mul(sub(p,R(1,2)),sub(p,R(1,2))));if(cmp(KL,pin)<=0)throw Error("KL");return{id:x.id,prob:x.prob.map(str),entropyNatsLower:str(iFloor(KL,n15)),pinskerLower:str(iFloor(pin,n15)),entropyBitsLower:str(iFloor(div(KL,ln2[1]),n15)),KLupper:str(iCeil(KLhi,n15)),err:x.err?str(x.err):undefined}});
 return out;
}