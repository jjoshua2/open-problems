function poles(inputs,h){
let S=10n**12n,hs=BigInt(h),D=65536,rep=[],pops=[],canon=[],bonds=[];
for(let i=0;i<16;i++)for(let j=i+1;j<16;j++)if(Math.abs(i%4-j%4)+Math.abs((i>>2)-(j>>2))===1)bonds.push((1<<i)|(1<<j));
for(let m=0;m<D;m++){let min=m,n=0;for(let i=0;i<16;i++)n+=(m>>i)&1;pops[m]=n;for(let t=0;t<2;t++)for(let a=0;a<2;a++)for(let b=0;b<2;b++){let z=0;for(let i=0;i<16;i++)if(m&(1<<i)){let x=i%4,y=i>>2;if(t)[x,y]=[y,x];if(a)x=3-x;if(b)y=3-y;z+=1<<(x+4*y)}min=Math.min(min,z)}canon[m]=min;if(min===m)rep.push(m)}
let index=new Map(rep.map((r,i)=>[r,i])),ans=[];
for(let k=0;k<3;k++){let p=k===1?1:0,deleted=k===2,q=canon.map(x=>BigInt(inputs[k].q[index.get(x)])),N=0n,H=0n,maxNum=null,maxDen=1n,n=0;
for(let i=0;i<D;i++){if(pops[i]%2!==p||(deleted&&i===0)){if(q[i]!==0n)throw Error('support');continue}let s=q[i];if(s<=0n)throw Error('positive');let v=hs*BigInt(16-2*pops[i])*s;for(let b of bonds)v+=2n*q[i^b];if(maxNum===null||v*maxDen>maxNum*s){maxNum=v;maxDen=s}N+=s*s;H-=s*v;n++}
let floor=(a,b)=>a/b-(a<0n&&a%b!==0n?1n:0n);let L=floor(-maxNum*S,2n*maxDen),U=-floor(-H*S,2n*N);ans.push({n,L:String(L),U:String(U),N:String(N),H:String(H)})}
return ans}
