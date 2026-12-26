function heldPair(A,table,expected,win){
 const C=32000,S=1000000,R=128000,N=(x)=>BigInt(x),rt=x=>{let z=Math.floor(Math.sqrt(x));if(z*z>x)z--;if((z+1)**2<=x)z++;if(!Number.isSafeInteger(x)||z*z>x||(z+1)**2<=x)throw Error('root');return z};
 let ar=[];for(let a of A.groups)for(let b=0;b<8;b++)ar.push({l:a.l.map((v,i)=>b&(1<<i)?-a.h[i]:v),h:a.h.map((v,i)=>b&(1<<i)?-a.l[i]:v),Q:a.Q});ar.push({dummy:true,Q:A.dummy});ar.sort((a,b)=>b.Q-a.Q);
 const n=ar.length,M=new Int32Array(n*n),Q=Int32Array.from(ar,a=>a.Q);let pairs=0,same=0,dummy=0;
 for(let i=0;i<n;i++)for(let j=i;j<n;j++){
  pairs++;if(i===j)same++;let a=ar[i],b=ar[j];if(a.dummy||b.dummy){dummy++;continue}let d2=0;for(let k=0;k<3;k++)d2+=Math.max(Math.abs(a.h[k]-b.l[k]),Math.abs(b.h[k]-a.l[k]))**2;let r=rt(d2);if(r*r<d2)r++;
  if(r>=R)continue;if(r===0)throw Error('zero radius');
  let v=Number(N(Math.max(0,table.h[Math.floor(r/125)][0]))*N(C)/N(r));if(v<0||v>=2**31)throw Error('pair range');
  // floor(r*1024/R)=floor(r/125) exactly.
  M[i*n+j]=M[j*n+i]=v;
 }
 function cost(w){let v=0;for(let i=0;i<4;i++){v-=Q[w[i]];for(let j=0;j<i;j++)v+=M[w[i]*n+w[j]]}return v}
 if(cost(win)!==expected)throw Error('target witness');
 const choose=(n,k)=>{let v=1;for(let i=1;i<=k;i++)v=v*(n+1-i)/i;if(!Number.isSafeInteger(v))throw Error('count');return v};
 let tests=0,sk1=0,sk2=0,sk3=0,sk4=0,lower=Infinity;
 // Prefix candidate exact pair terms. For completion drop all further nonnegative pair
 // terms, replace all remaining Q by largest admissible Q; count every skipped continuation.
 for(let i=0;i<n;i++){
  if(-4*Q[i]>=expected){sk1+=choose(n-i+2,3);continue}
  for(let j=i;j<n;j++){
   let p=-Q[i]-Q[j]+M[i*n+j];if(p-2*Q[j]>=expected){sk2+=choose(n-j+1,2);continue}
   for(let k=j;k<n;k++){
    let z=p-Q[k]+M[i*n+k]+M[j*n+k];if(z-Q[k]>=expected){sk3+=n-k;continue}
    for(let l=k;l<n;l++){if(z-Q[l]>=expected){sk4+=n-l;break}let v=z-Q[l]+M[i*n+l]+M[j*n+l]+M[k*n+l];tests++;lower=Math.min(lower,v);if(v<expected)throw Error('lower found');}
   }
  }
 }
 let total=tests+sk1+sk2+sk3+sk4;if(total!==choose(n+3,4))throw Error('complete count mismatch');
 return {n,ar,pairs,same,dummy,target:expected,win,witness:cost(win),tests,sk1,sk2,sk3,sk4,total,lowerTested:lower===Infinity?null:lower};
}