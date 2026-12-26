function moments(q){
 let n=q.n,masks=[];for(let m=0;m<1<<n;m++){let p=0;for(let k=m;k;k&=k-1)p++;if(p===n/2)masks.push(m)}let M=masks.length,ix=new Map(masks.map((x,i)=>[x,i])),Z=0,D=0,A=0,B=0,C=0,K=Array(n-1).fill(0);
 for(let i=0;i<M;i++)for(let j=0;j<M;j++){let v=q.q[i*M+j][0],a=masks[i],b=masks[j],d=[],x=v*v;Z+=x;
 for(let p=0;p<n;p++){d[p]=(a>>p&1)+(b>>p&1)-1;if(d[p]===1)D+=x;}
 for(let p=0;p<n;p++){let e=(d[p-1]||0)+(d[p+1]||0);A+=x*d[p]*d[p];B+=x*d[p]*e;C+=x*e*e;}
 for(let s=0;s<2;s++){let mask=s?b:a;for(let p=0;p<n-1;p++)if(((mask>>p)^(mask>>(p+1)))&1){let z=mask^(3<<p),u=s?i*M+ix.get(z):ix.get(z)*M+j;K[p]-=v*q.q[u][0]}}}
 return {Z,D:D/Z,A:A/Z,B:B/Z,C:C/Z,K:K.map(x=>x/Z)}
}
function evalp(q,m,s,t){let n=q.n,c=q.g*q.g/q.w,c2=c/(2*q.w);
 let diag=q.U*m.D+c*(-n-2*m.D+(s-1)**2*m.A+2*(s-1)*t*m.B+t*t*m.C);
 let kin=m.K.reduce((acc,k,p)=>acc+k*Math.exp(-c2*(2*(s-t)**2+(Number(p>0)+Number(p<n-2))*t*t)),0);return (diag+kin)/n;
}
function sweep(q){let m=moments(q),best=[Infinity];for(let i=65;i<=110;i++)for(let j=-30;j<=30;j++){let e=evalp(q,m,i/100,j/100);if(e<best[0])best=[e,i/100,j/100]}return{U:q.U,best,m,old:evalp(q,m,q.ss[0],0)};
}