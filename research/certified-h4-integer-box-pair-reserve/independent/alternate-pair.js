function altPair(A,table){
 const S=1000000,R=128000,C=32000,rt=x=>{if(!Number.isSafeInteger(x)||x<0)throw Error('sqrt domain');let z=Math.floor(Math.sqrt(x));if(z*z>x)z--;if((z+1)**2<=x)z++;if(z*z>x||(z+1)**2<=x)throw Error('root correction');return z};
 let ar=[];for(let a of A.groups)for(let b=0;b<8;b++)ar.push({l:a.l.map((v,i)=>b&(1<<i)?-a.h[i]:v),h:a.h.map((v,i)=>b&(1<<i)?-a.l[i]:v),Q:a.Q});ar.push({dummy:true,Q:A.dummy});ar.sort((a,b)=>b.Q-a.Q);
 const n=ar.length,M=new Int32Array(n*n),direct=new Int32Array(n*n);let pairCount=0,same=0,dummy=0,strict=0,tested=0,largest=0;
 const floor=(a,b)=>a/b,poly=(r)=>{let t=BigInt(r),R0=BigInt(R),z=R0-t;return (z**4n*(5n*R0*R0+8n*t*R0+2n*t*t)*BigInt(S*C))/(5n*R0**6n*t)};
 for(let i=0;i<n;i++)for(let j=i;j<n;j++){
  pairCount++;if(i===j)same++;
  let a=ar[i],b=ar[j];if(a.dummy||b.dummy){dummy++;continue}
  let d2=0;for(let k=0;k<3;k++){let z=Math.max(a.h[k],b.h[k])-Math.min(a.l[k],b.l[k]); // alternative farthest cross endpoints, not same-side width
    z=Math.max(Math.abs(a.h[k]-b.l[k]),Math.abs(b.h[k]-a.l[k])); d2+=z*z;}
  let r=rt(d2);if(r*r<d2)r++;if(r>=R)continue;if(r===0)throw Error('zero group width');
  const binned=BigInt(Math.max(0,table.h[Math.floor(r*1024/R)][0])),v=Number(floor(binned*BigInt(C),BigInt(r))),w=Number(poly(r));if(w<v)throw Error('direct h lower than conservative table');
  M[i*n+j]=M[j*n+i]=v;direct[i*n+j]=direct[j*n+i]=w;if(w>v)strict++;largest=Math.max(w,largest);if(v<0||w>=2**31)throw Error('range');
 }
 const Q=Int32Array.from(ar,x=>x.Q);
 function min(M){let val=Infinity,win=[],count=0;for(let i=0;i<n;i++)for(let j=0;j<=i;j++)for(let k=0;k<=j;k++){const p=-Q[i]-Q[j]-Q[k]+M[i*n+j]+M[i*n+k]+M[j*n+k];for(let l=0;l<=k;l++){const v=p-Q[l]+M[l*n+i]+M[l*n+j]+M[l*n+k];if(v<val){val=v;win=[l,k,j,i]}}count+=k+1}return {val,win,count};}
 return {n,ar,pairCount,same,dummy,strictDirectPairs:strict,largest,exactTableMin:min(M),directPointDiagnostic:min(direct)};
}