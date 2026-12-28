function fastGroup(A,B,same,deg,begin=0,end=A.length){
const K=16n*10n**11n,G=114891252931n,K2=K*K,enc=a=>a.reduce((k,i)=>k*32+i+1,0),dec=k=>{let a=[];while(k){a.unshift(k%32-1);k=Math.floor(k/32)}return a},add=(m,k,c)=>{if(c){let v=(m.get(k)||0n)+c;if(v)m.set(k,v);else m.delete(k)}},monCache=new Map,wCache=new Map,bin=(n,k)=>{let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n+1-i)/BigInt(i);return x};
function mono(k){if(monCache.has(k))return monCache.get(k);let ids=dec(k),cnt=[];for(let i of ids){if(cnt.at(-1)?.[0]===i)cnt.at(-1)[1]++;else cnt.push([i,1])}let m=cnt.reduce((s,[i])=>s|(1<<i),0),out={cnt,m,deg:ids.length,plans:new Map};monCache.set(k,out);return out}
function plan(k,z,actualMask){
 let mask=actualMask&z.m;if(z.plans.has(mask))return z.plans.get(mask);let out=[];
 function recur(i,retained,shift,fac){if(retained.length>deg)return;if(i===z.cnt.length){out.push([enc(retained),shift,fac]);return}
  let[j,n]=z.cnt[i],lo=(mask&(1<<j))?0:n;
  for(let m=lo;m<=n;m++){let a=Array(m).fill(j),r=n-m;recur(i+1,retained.concat(a),r?shift.concat([[j,r]]):shift,fac*bin(n,m))}
 }recur(0,[],[],1n);z.plans.set(mask,out);return out;
}
function jet(a,mask,powers,negative){let out=new Map;for(let [mon,c,z]of a.m){
 if(!(z.m&mask)){if(z.deg<=deg)add(out,mon,c);continue;}
 for(let [key,shift,f]of plan(mon,z,mask)){let v=c*f;for(let [i,r]of shift){v*=powers[i][r];if(negative&&r%2)v=-v;}add(out,key,v)}
 }return out}
function wt(k){if(wCache.has(k))return wCache.get(k);let z=mono(k),w=K2**BigInt(z.deg);for(let [i,n]of z.cnt)for(let j=2;j<=n;j++)w*=BigInt(j);wCache.set(k,w);return w}
let prep=A=>A.map(a=>({p:a.p,m:a.m.map(([k,c])=>[k,BigInt(c),mono(k)])}));
let X=prep(A),Y=same?X:prep(B),sums=new Map,pairs=0;
for(let i=begin;i<end;i++)for(let j=0;j<(same?i+1:Y.length);j++){
 let a=X[i],b=Y[j],dif=a.p.map((p,k)=>b.p[k]-p),d=0,mask=0,powers=Array(30);
 for(let i=0;i<30;i++)if(dif[i]){d+=dif[i]*dif[i];mask|=1<<i;let f=G*BigInt(dif[i]),p=[1n];for(let k=1;k<=deg+1;k++)p.push(p.at(-1)*f);powers[i]=p;}
 let J=jet(a,mask,powers,false),P=jet(b,mask,powers,true),v=0n;
 let small=J.size<=P.size?J:P,large=J.size<=P.size?P:J;
 for(let [k,c]of small)if(large.has(k))v+=c*large.get(k)*wt(k);
 if(same&&i!==j)v*=2n;add(sums,d,v);pairs++;
}return{pairs,groups:[...sums].sort((a,b)=>a[0]-b[0]).map(([d,c])=>[d,String(c)])}
}