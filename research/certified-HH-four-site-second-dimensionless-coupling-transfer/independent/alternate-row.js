function decode(parts,strings){
const A="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/",map=new Map([...A].map((x,i)=>[x,i])),Q=[];for(let j=0;j<parts.length;j++){let p=parts[j],s=strings[j];if(p.start!==Q.length||s.length!==8*p.count)throw Error("offset");for(let i=0;i<s.length;i+=8){let bytes=[],word=0,nb=0;for(let c of s.slice(i,i+8)){if(!map.has(c))throw Error("alphabet");word=word*64+map.get(c);nb+=6;if(nb>=8){nb-=8;bytes.push(word>>nb);word&=(1<<nb)-1;}}let z=0n;for(let i=0;i<6;i++)z+=BigInt(bytes[i])<<(8n*BigInt(i));if(z<=0n||z>=(1n<<48n))throw Error("q");Q.push(z);}}return Q;
}
function independent(t,Q,ell=t.ell){
const k=t.k,M=t.M,P=M+1,B=M+2,np=P**k,N=1<<k,g=BigInt(t.G),b=10n**11n,S=2700n*b*b;
if(![1,2].includes(t.U)||t.G!=="316227766017"||!([2,3,4].includes(k))||![6,8].includes(M)||t.u>t.d||t.u+t.d>k||String(t.wn)!==String([2,3,3,2].slice(0,k))||String(t.dn)!==String([1,26,26,1].slice(0,k))||Q.some(x=>x<=0n))throw Error("params");
const W=t.wn.map(x=>BigInt(x)*S/10n),delta=t.dn.map(x=>BigInt(x)*S*(2n*g*g-5n*BigInt(t.U)*b*b)/(540n*b*b)),couple=W.map(x=>x*g/b),self=W.map(x=>x*g*g/(5n*b*b));
for(let i=0;i<k;i++)if(W[i]<=0n||delta[i]<0n||W[i]*g%b||W[i]*g*g%(5n*b*b)||BigInt(t.dn[i])*S*(2n*g*g-5n*BigInt(t.U)*b*b)%(540n*b*b))throw Error("exact scale");
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n},states=[];for(let a=0;a<N;a++)for(let d=0;d<N;d++)if(pop(a)===t.u&&pop(d)===t.d)states.push(a+N*d);
if(Q.length!==states.length*np||Q.length!==t.count)throw Error("dim");let idx=new Map(states.map((x,i)=>[x,i])),stride=Array.from({length:k},(_,i)=>P**i),phon=[];
for(let x=0;x<B**k;x++){let a=[],j=0,d=0n;for(let i=0;i<k;i++){let m=Math.floor(x/B**i)%B;a.push(m);j+=Math.min(M,m)*stride[i];d+=5n*W[i]*BigInt(m);}phon.push({a,j,d})}
let count=0,bad=0,low=null,den=1n,where=null,minMargin=null,car=0;
for(let [e,s]of states.entries()){let occ=[],diag=0n,links=[];for(let i=0;i<k;i++){let n=BigInt(((s>>i)&1)+((s>>(i+k))&1));occ.push(n);diag+=self[i]*n*n+(n===1n?delta[i]:0n);if(10n*W[i]-couple[i]*n<=0n)throw Error("tail");}
for(let x=0;x<2;x++)for(let i=0;i<k-1;i++)for(let [a,d] of [[x*k+i,x*k+i+1],[x*k+i+1,x*k+i]]){if(!(s&(1<<d))||(s&(1<<a)))continue;let z=pop(s&((1<<d)-1)),v=s^(1<<d);z+=pop(v&((1<<a)-1));v|=1<<a;if(z%2||!idx.has(v))throw Error("CAR");links.push(idx.get(v));car++}if(new Set(links).size!==links.length)throw Error("dup");
for(let {a,j,d}of phon){let q=Q[e*np+j],de=2n*S*q,rr=2n*(diag+d)*q;for(let l of links)rr-=2n*(S/3n)*Q[l*np+j];for(let i=0;i<k;i++){let x=a[i],c=2n*couple[i]*occ[i],off=e*np+j;if(x<M)rr-=c*Q[off+stride[i]];else rr-=2n*c*q;if(x>0&&x<=M)rr-=c*BigInt(x)*Q[off-stride[i]];else if(x>M)rr-=c*BigInt(x)*q/2n;}
if(low===null||rr*den<low*de){low=rr;den=de;where={e,a}}let margin=1000n*rr-BigInt(ell)*de;if(margin<0n)bad++;if(minMargin===null||margin<minMargin)minMargin=margin;count++;}}
return {U:t.U,G:t.G,ell,u:t.u,d:t.d,k,M,count,bad,minimum:[String(low),String(den)],where,minMargin:String(minMargin),car,qcount:Q.length};
}