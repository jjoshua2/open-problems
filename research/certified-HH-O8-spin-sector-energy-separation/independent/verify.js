function independent(W){
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n}, B=10n**12n,fl=(n,d)=>n/d-(n<0n&&n%d!==0n?1n:0n),ce=(n,d)=>-fl(-n,d),L=-11037635194564n,U=-10436810487520n;
function transform(u,d){let seq=[],z=0;for(let i=0;i<8;i++)if(u>>i&1){seq.push(2*i);z|=1<<(2*i)}for(let i=0;i<8;i++)if(d>>i&1){seq.push(2*i+1);z|=1<<(2*i+1)}let parity=seq.reduce((n,x,i)=>n+seq.slice(i+1).filter(y=>y<x).length,0)%2;return [z,parity?-1n:1n]}
function apply(z,f,t){if(!(z>>f&1))return null;let c=pop(z&((1<<f)-1))%2?-1n:1n;z^=1<<f;if(z>>t&1)return null;c*=pop(z&((1<<t)-1))%2?-1n:1n;return [z|(1<<t),c]}
function sector(m){let st=[];for(let u=0;u<256;u++)if(pop(u)===4+m)for(let d=0;d<256;d++)if(pop(d)===4-m){let [z,g]=transform(u,d),C=Array.from({length:8},(_,i)=>(u>>i&1)+(d>>i&1)-1),D=pop(u&d);if(C.reduce((a,c)=>a+c*c,0)!==2*D||C.reduce((a,c)=>a+c,0))throw Error('charge');st.push({z,g,D,C})}return st}
let rows=[],projected=[],onePhonon=[],checks=[];for(let m=0;m<=4;m++){let A=sector(m),P=new Map(A.map((a,i)=>[a.z,i])),orig=W[m].map(BigInt),q=A.map((a,i)=>a.g*orig[i]);if(orig.length!==A.length||orig.some(x=>x<=0n))throw Error('witness');
let edges=[],raiseEdges=[],R=m<4?sector(m+1):[],RI=new Map(R.map((a,i)=>[a.z,i]));for(let i=0;i<A.length;i++){let a=A[i];for(let site=0;site<7;site++)for(let spin=0;spin<2;spin++)for(let dir of [-1,1]){let f=2*(site+(dir<0))+spin,t=2*(site+(dir>0))+spin,o=apply(a.z,f,t);if(o){let j=P.get(o[0]);if(j===undefined||o[1]*a.g*A[j].g!==1n)throw Error('hop gauge');edges.push([i,j,-o[1]])}}for(let site=0;site<8;site++){let o=apply(a.z,2*site+1,2*site);if(o){let j=RI.get(o[0]);if(j===undefined)throw Error('raise');raiseEdges.push([i,j,o[1]])}}}
let directed=new Set(edges.map(([i,j,s])=>i+','+j+','+s));if(directed.size!==edges.length||edges.some(([i,j,s])=>!directed.has(j+','+i+','+s)))throw Error('Hermitian');
let N=0n,Di=0n,D2=0n,T=0n,T1=0n,hop=A.map(()=>0n);for(let [i,j,s]of edges){hop[i]+=s*q[j];T+=s*q[i]*q[j];let Cprod=A[i].C.reduce((a,c,k)=>a+c*A[j].C[k],0);T1+=s*q[i]*q[j]*BigInt(Cprod)}
let lb=null;for(let i=0;i<A.length;i++){let d=BigInt(A[i].D),c=orig[i];N+=c*c;Di+=d*c*c;D2+=d*d*c*c;let r=fl(B*((6n*d-8n)*c+A[i].g*hop[i]),c);if(lb===null||r<lb)lb=r}
let E=T+8n*Di-8n*N,ub=ce(B*E,N);rows.push({m,n:A.length,links:edges.length,lb,ub,T,Di,N,E,lowerGap:lb-U,upperGap:ub-L});
let N1=2n*Di,H01=Di,H1x4=4n*T1+64n*D2-31n*N1,tests=[];for(let [a,b]of [[0,1],[1,4],[1,2],[1,1],[2,1],[4,1]]){let v=BigInt(a),u=BigInt(b),norm=u*u*N+v*v*N1,energy4=4n*u*u*E-8n*u*v*H01+v*v*H1x4;tests.push({a,b,upper:ce(B*energy4,4n*norm),norm,energy4})}
onePhonon.push({m,N,N1,H0:E,H01,H1x4,T1,D2,tests});
if(m>0){function up(q){let z=R.map(()=>0n);for(let[i,j,s]of raiseEdges)z[j]+=s*q[i];return z}function down(z){let q=A.map(()=>0n);for(let[i,j,s]of raiseEdges)q[i]+=s*z[j];return q}let factors=[];for(let s=m+1;s<=4;s++){let f=BigInt(s*(s+1)-m*(m+1)),t=down(up(q));q=q.map((x,i)=>f*x-t[i]);factors.push(String(f))}if(q.every(x=>x===0n)||up(q).some(x=>x!==0n))throw Error('highest');
N=q.reduce((a,x)=>a+x*x,0n);Di=q.reduce((a,x,i)=>a+BigInt(A[i].D)*x*x,0n);T=edges.reduce((a,[i,j,s])=>a+s*q[i]*q[j],0n);E=T+8n*Di-8n*N;projected.push({m,factors,raiseLinks:raiseEdges.length,N,T,Di,E,U:ce(B*E,N)})}
checks.push({m,negativeGauge:A.filter(a=>a.g<0n).length,negativePhysicalHopSign:edges.filter(e=>e[2]<0n).length,negativeRaiseSign:raiseEdges.filter(e=>e[2]<0n).length})
}
return JSON.parse(JSON.stringify({rows,projected,onePhonon,checks},(_,x)=>typeof x==='bigint'?String(x):x))
}