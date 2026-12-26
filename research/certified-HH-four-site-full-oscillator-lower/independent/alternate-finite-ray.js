function ray(t,encoded){
const alpha="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/",Q=[];let off=0;
for(let [i,p]of t.parts.entries()){let s=encoded[i];if(off!==p.start||s.length!==8*p.count)throw Error("chunk");for(let j=0;j<s.length;j+=8){let bytes=[];for(let h=0;h<8;h+=4){let x=0;for(let d=0;d<4;d++){let z=alpha.indexOf(s[j+h+d]);if(z<0)throw Error('char');x=64*x+z}bytes.push(x>>>16,(x>>>8)&255,x&255)}let q=bytes.reduce((v,b,i)=>v+(BigInt(b)<<(8n*BigInt(i))),0n);if(q<=0n)throw Error('positive');Q.push(q)}off+=p.count;}
let M=t.M,P=M+1,k=t.k,N=1<<k,np=P**k,W=t.W.map(BigInt),D=t.delta.map(BigInt),pc=x=>{let n=0;while(x){x&=x-1;n++}return n},states=[];
for(let a=0;a<N;a++)for(let b=0;b<N;b++)if(pc(a)===t.u&&pc(b)===t.d)states.push(a+b*N);if(Q.length!==states.length*np||Q.length!==t.count)throw Error('dim');let idx=new Map(states.map((s,i)=>[s,i])),factor=[1n];for(let i=1;i<=M;i++)factor.push(factor[i-1]*BigInt(i));let f=factor[M]**BigInt(k),weights=[];for(let j=0;j<np;j++){let a=Array.from({length:k},(_,i)=>Math.floor(j/P**i)%P),d=a.reduce((z,x)=>z*factor[x],1n);if(f%d)throw Error('factor');weights.push({a,w:f/d});}
let norm=0n,H=0n;for(let [e,s]of states.entries()){let occ=Array.from({length:k},(_,i)=>BigInt(((s>>i)&1)+((s>>(i+k))&1))),link=[];for(let p=0;p<2;p++)for(let i=0;i<k-1;i++){let a=p*k+i,b=a+1;if(((s>>a)^(s>>b))&1){let z=idx.get(s^(1<<a)^(1<<b));if(z>e)link.push(z)}}for(let [m,{a,w}] of weights.entries()){let q=Q[e*np+m],z=q*q*w;norm+=z;let diag=0n;for(let i=0;i<k;i++){let n=occ[i],j=a[i];diag+=5n*W[i]*BigInt(j)+16n*W[i]*n*n/5n;
if(n===1n)diag+=D[i];if(j<M)H-=8n*W[i]*n*q*Q[e*np+m+P**i]*w;}
H+=diag*z;for(let l of link)H-=4000n*q*Q[l*np+m]*w;
}}
return {Norm:String(norm),H:String(H),den:String(norm*6000n)};
}