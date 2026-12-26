function independent(t,encoded){
const B64="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/",lut=new Map([...B64].map((x,i)=>[x,i])),Q=[];let starts=0;
for(let j=0;j<t.parts.length;j++){let p=t.parts[j],s=encoded[j];if(p.start!==starts||s.length!==8*p.count)throw Error("chunk");for(let i=0;i<s.length;i+=8){let bytes=[],word=0,nb=0;for(let c of s.slice(i,i+8)){if(!lut.has(c))throw Error("alphabet");word=word*64+lut.get(c);nb+=6;if(nb>=8){nb-=8;bytes.push(word>>nb);word&=(1<<nb)-1;}}let z=0n;for(let i=0;i<6;i++)z+=BigInt(bytes[i])<<(8n*BigInt(i));if(z<=0n||z>=(1n<<48n))throw Error("positive uint48");Q.push(z);}starts+=p.count;}
if(Q.length!==t.count)throw Error("count");
const k=t.k,M=t.M,K=1<<k,P=M+1,B=M+2,np=P**k,pc=v=>{let c=0;while(v){v&=v-1;c++}return c};
const states=[];for(let a=0;a<K;a++)for(let b=0;b<K;b++)if(pc(a)===t.u&&pc(b)===t.d)states.push(a+K*b);
if(Q.length!==states.length*np)throw Error("dim");let idx=new Map(states.map((x,i)=>[x,i]));
const expectedW=[1200,1800,1800,1200].slice(0,k),expectedD=[300,7800,7800,300].slice(0,k);if(String(t.W)!==String(expectedW)||String(t.delta)!==String(expectedD)||M!==((k===4&&t.u===2&&t.d===2)?8:6))throw Error("params");
let W=expectedW.map(BigInt),D=expectedD.map(BigInt),stride=Array.from({length:k},(_,i)=>P**i),L={2:232n,3:257n,4:289n}[k],count=0,bad=0,bad288=0,minN=null,minD=1n,where=null,margin=null,margin288=null,car=0;
const phonon=[];for(let m=0;m<B**k;m++){let a=[],j=0,diag=0n;for(let i=0;i<k;i++){let x=Math.floor(m/B**i)%B;a.push(x);j+=Math.min(M,x)*stride[i];diag+=5n*W[i]*BigInt(x)}phonon.push({a,j,diag});}
for(let [e,s] of states.entries()){let occ=[],diag=0n,links=[];for(let i=0;i<k;i++){let n=((s>>i)&1)+((s>>(i+k))&1);occ.push(BigInt(n));diag+=(16n*W[i]*BigInt(n*n))/5n+(n===1?D[i]:0n);}
for(let p=0;p<2;p++)for(let i=0;i<k-1;i++)for(let [a,b] of [[p*k+i,p*k+i+1],[p*k+i+1,p*k+i]]){if(!(s&(1<<b))||(s&(1<<a)))continue;let z=pc(s&((1<<b)-1)),v=s^(1<<b);z+=pc(v&((1<<a)-1));v|=1<<a;if(z%2||!idx.has(v))throw Error("CAR");links.push(idx.get(v));car++}
if(new Set(links).size!==links.length)throw Error("dup");
for(let {a,j,diag:ph} of phonon){let q=Q[e*np+j],den=12000n*q,rr=2n*(diag+ph)*q;
for(let b of links)rr-=4000n*Q[b*np+j];
for(let i=0;i<k;i++){let n=occ[i],x=a[i],z=8n*W[i]*n,base=e*np+j;
if(x<M)rr-=z*Q[base+stride[i]];else rr-=z*2n*q;
if(x>0&&x<=M)rr-=z*BigInt(x)*Q[base-stride[i]];
else if(x>M)rr-=z*BigInt(x)*q/2n;
if(5n*W[i]-2n*W[i]*n<=0n)throw Error("tail");
}
if(minN===null||rr*minD<minN*den){minN=rr;minD=den;where={e,a}}
let m=1000n*rr+L*den;if(m<0n)bad++;if(margin===null||m<margin)margin=m;
let t2=1000n*rr+288n*den;if(t2<0n)bad288++;if(margin288===null||t2<margin288)margin288=t2;count++;
}}
return {u:t.u,d:t.d,k,M,count,bad,minimum:[String(minN),String(minD)],where,minMargin:String(margin),bad288,minMargin288:String(margin288),car,qcount:Q.length};
}