
function altGeometry(holeCount){
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n},edges=[];
for(let a=0;a<12;a++)for(let b=a+1;b<12;b++){let x=a>>1,y=b>>1,u=a%2,v=b%2;if(x===y&&u!==v)edges.push([a,b,2,1]);else if(u===v&&(y-x===1||y-x===5))edges.push([a,b,u===0?2:1,y-x===5?-1:1]);}
const states=[],index=new Map(),full=4095;
for(let h=0;h<(holeCount?12:1);h++)for(let u=0;u<=full;u++)if(pc(u)===6&&(!holeCount||!(u>>h&1))){let d=full^u^(holeCount?1<<h:0),f=0;for(let j=0;j<12;j++){if(u>>j&1)f|=1<<(2*j);if(d>>j&1)f|=1<<(2*j+1)}index.set(f,states.length);states.push({h:holeCount?h:-1,u,d,f})}
function op(f,j,create){let bit=1<<j;if(Boolean(f&bit)===create)return null;return [f^bit,pc(f&(bit-1))%2?-1:1]}
function seq(f,ops){let s=1;for(let [j,c] of ops){let v=op(f,j,c);if(!v)return null;[f]=v;s*=v[1]}return [f,s]}
const columns=states.map(({h,f,u,d},k)=>{let z=new Map,add=(j,v)=>{if(j===undefined)throw Error("sector closure");z.set(j,(z.get(j)||0)+v)},diag=holeCount&&h%2===1?-5:0;
for(let [a,b,w,t] of edges){let aa=(u>>a&1)-(d>>a&1),bb=(u>>b&1)-(d>>b&1);if(aa&&bb&&aa===-bb){diag-=w;let c=aa>0?0:1,d1=1-c;let r=seq(f,[[2*b+d1,false],[2*b+c,true],[2*a+c,false],[2*a+d1,true]]);add(index.get(r[0]),w*r[1]);}else if((aa===0)!==(bb===0)){let src=aa?a:b,dst=aa?b:a,c=(aa||bb)>0?0:1,r=seq(f,[[2*src+c,false],[2*dst+c,true]]);add(index.get(r[0]),-4*w*t*r[1]);}}
add(k,diag);return z});
let N=states.length;for(let i=0;i<N;i++)for(let [j,v] of columns[i])if(columns[j].get(i)!==v)throw Error("Hermitian");
const trans=states.map(({f})=>{let j=[],sgn=1;for(let i=0;i<24;i++)if(f>>i&1){let v=(i+4)%24;if(i>=20)sgn*=-1;for(let a of j)if(a>v)sgn*=-1;j.push(v)}return [index.get(j.reduce((s,i)=>s|(1<<i),0)),sgn]});
return {states,index,columns,trans,edges};}
function orbit(){let {states,columns,trans,edges}=altGeometry(1),N=states.length,M=N/6,rep=new Int32Array(N).fill(-1),power=new Int8Array(N),phase=new Int8Array(N);for(let a=0;a<M;a++){let k=a,s=1;for(let r=0;r<6;r++){if(rep[k]>=0)throw Error("orbit overlap");rep[k]=a;power[k]=r;phase[k]=s;let t=trans[k];k=t[0];s*=t[1]}if(k!==a||s!==-1)throw Error("T6")}
let comm=0;for(let i=0;i<N;i++){let [k,s]=trans[i],a=columns[i],b=columns[k];if(a.size!==b.size)throw Error("nnz");for(let [j,v]of a){let [l,t]=trans[j];if(b.get(l)!==v*s*t)throw Error("comm")}comm++}
return {N,M,Q:N/12,rep,power,phase,columns,comm,edges};}

function verifyH0(Q){let {states,columns}=altGeometry(0),q=Q.map(BigInt),N=states.length;if(q.length!==N||q.some(x=>x<=0n))throw Error("weights");let hi=0n,hd=1n,num=0n,den=0n;let gauge=states.map(({u})=>{let s=1;for(let j=0;j<12;j++)if(((j>>1)+j%2)%2===0&&(u>>j&1))s*=-1;return s});for(let i=0;i<N;i++){let z=0n;for(let [j,v] of columns[i]){let w=-v*gauge[i]*gauge[j];if(w<0)throw Error("gauge");z+=BigInt(w)*q[j]}num-=q[i]*z;den+=8n*q[i]*q[i];if(z*hd>hi*q[i]){hi=z;hd=q[i]}}let S=10n**12n;return {N,ratio:[String(hi),String(hd)],num:String(num),den:String(den),lower12:String(-((hi*S+8n*hd-1n)/(8n*hd))),upper12:String(num*S/den)}}
// Call verifyH0(author weights).
