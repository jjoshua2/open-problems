function alternate(C){
 const ck=(b,s)=>{if(!b)throw Error(s)}, pc=x=>{let c=0;for(;x;x>>=1)c+=x&1;return c};
 let all=[],pivots=0;for(let {k,j,lo,hi,D,scale} of C){let basis=Array.from({length:1<<k},(_,i)=>(1<<k)-1-i).filter(x=>pc(x)===k/2),n=basis.length,ix=new Map(basis.map((x,i)=>[x,i])),B=Array.from({length:n},()=>Array(n).fill(0n));
 for(let d=1;d<3;d++)for(let a=0;a+d<k;a++){let b=a+d,w=BigInt(d===1?-10*(k-2):j*(k-1));for(let x of basis){let i=ix.get(x),y=(x>>a&1)===(x>>b&1)?x:x^(1<<a)^(1<<b);B[ix.get(y)][i]+=2n*w;B[i][i]-=w;}}
 let pro=[];for(let side of [-1,1]){let cut=side===-1?lo:hi,sg=BigInt(-side),M=B.map((row,i)=>row.map((x,t)=>sg*(x*BigInt(scale)-(t===i?BigInt(D)*BigInt(cut):0n)))),last=1n,first=null,mn=null;
 // Reversed-mask order fractional-free Schur on full lower square. Independent leading minor list.
 for(let m=0;m<n;m++){let p=M[m][m];ck(p>0n,'PD');if(first===null)first=p;mn=mn===null?p:p<mn?p:mn;for(let i=m+1;i<n;i++)for(let t=m+1;t<n;t++){let h=p*M[i][t]-M[i][m]*M[m][t];ck(h%last===0n,'division');M[i][t]=h/last;}last=p;}
 pro.push({first:String(first),min:String(mn),last:String(last),n});pivots+=n;}
 all.push({k,j,checks:pro});
 }
 // Explicit full 4-spin physical integer exchange matrix, transpose on even bits, signed spin flip (iY) only on even bits.
 let N=4,A=Array.from({length:16},()=>Array(16).fill(0)),want=A.map(r=>r.map(()=>0));for(let d=1;d<=2;d++)for(let a=0;a+d<N;a++)for(let x=0;x<16;x++){let b=a+d,y=(x>>a&1)===(x>>b&1)?x:x^(1<<a)^(1<<b),w=d===1?10:3;A[y][x]+=2*w;A[x][x]-=w;let u=d===1?-w:w;want[y][x]+=2*u;want[x][x]-=u;}
 const mask=5,sg=x=>pc(x&mask)%2?-1:1;
 let control=0;for(let x=0;x<16;x++)for(let y=0;y<16;y++){let a=x^mask,b=y^mask,aa=(a&~mask)|(b&mask),bb=(b&~mask)|(a&mask);ck(sg(a)*sg(b)*A[aa][bb]===want[x][y],'PT literal');control++;}
 let covers=[];for(let k of [4,6,8]){let cnt=Array.from({length:2},()=>Array(100).fill(0));for(let x=0;x<100;x++)for(let a=0;a<k;a++)for(let b=a+1;b<k&&b-a<=2;b++){let u=(a+x)%100,v=(b+x)%100,d=b-a;ck(((u^v)&1)===(d%2),'cut');cnt[d-1][u]++;}ck(cnt.every((row,d)=>row.every(x=>x===k-d-1)),'coverage');covers.push({k,NN:cnt[0][0],NNN:cnt[1][0],wrapNN:cnt[0][99],wrapNNN:cnt[1][98]+cnt[1][99]});}
return {all,pivots,control,covers};
}