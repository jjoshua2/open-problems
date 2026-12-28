function independent(channel,q,prior){
const S=10n**40n,T=10n**12n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b,abs=a=>a<0n?-a:a,plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],mul=(a,b)=>{let p=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((x,y)=>x<y?-1:x>y?1:0);return[fl(p[0],S),ce(p[3],S)]};
function dec(v){let sg=v[0]==='-'?-1n:1n,[a,b='']=v.replace('-','').split('.');return sg*BigInt(a+b)*S/10n**BigInt(b.length)}
function root(n){let l=0n,u=1n<<BigInt((n.toString(2).length+2)>>1);while(u-l>1n){let m=(l+u)>>1n;if(m*m<=n)l=m;else u=m}return l}
function ep(n){if(n>=160n*S)return[0n,1n];let H=0,d=1n;while(n*8n>S*d){d*=2n;H++}let y=[fl(n,d),ce(n,d)],v=[S,S],sum=[S,S],hi=0n;for(let k=1;k<=33;k++){let p=mul(v,y);v=[fl(p[0],BigInt(k)),ce(p[1],BigInt(k))];if(k%2)sum=[sum[0]-v[1],sum[1]-v[0]];else sum=plus(sum,v);if(k===32)hi=sum[1]}let l=sum[0],u=hi;for(let k=0;k<H;k++){l=fl(l*l,S);u=ce(u*u,S)}return[l,u]}
let terms=channel.map(z=>z.map(dec)),nodes=[];for(let k=0;k<=160000;){nodes.push(k);if(k===160000)break;k+=k<16000?5:k<32000?10:k<64000?40:160}
q=q.map(BigInt);if(q.length!==nodes.length||q[0]||q.at(-1))throw Error('grid');
let C=terms.reduce((z,[a,c])=>z+ce(abs(c)*S,2n*a),0n),exp1=ep(S),tt=terms.map(([a,c])=>{let R=nodes.map(x=>BigInt(x)**2n*S/16000000n),X=R.map(z=>[fl(z*a,S),ce(z*a,S)]),v=X.map(([l,u],i)=>mul([R[i],R[i]],[ep(u)[0],ep(l)[1]])),critical=ce(exp1[1]*S,a);return{a,c,R,X,v,critical}});
let Z=0n,L=0n,U=0n,K=0n;
for(let i=nodes.length-2;i>=0;i--){let W=[0n,0n];for(let z of tt){let lo=min(z.v[i][0],z.v[i+1][0]),hi=max(z.v[i][1],z.v[i+1][1]);if(z.X[i][0]<=S&&z.X[i+1][1]>=S)hi=max(hi,z.critical);W=plus(W,mul([z.c,z.c],[lo,hi]))}
let a=q[i],b=q[i+1],n=BigInt(nodes[i+1]-nodes[i])*(a*a+a*b+b*b);Z+=n;L+=n*W[0];U+=n*W[1];K+=n*max(abs(W[0]),abs(W[1]))**2n}
let M=[fl(L,Z),ce(U,Z)],norm2=ce(K,Z*S),r=root(norm2*S),norm=r*r===norm2*S?r:r+1n;
function calc(res){let d=BigInt(res.d[0])*S/T,err=ce(2n*d*norm,S)+ce(C*d*d,S*S),un=ce(2n*C*d,S);
let F=(m,e)=>[fl((3n*S+2n*(m[0]-e))*T,3n*S),ce((3n*S+2n*(m[1]+e))*T,3n*S)];
let a=F(M,err),u=F(M,un),cr=F([0n,0n],C);
function rows(f){return res.rows.map(r=>{let [l,h]=f,[x,y]=r.osc.map(BigInt);if(l<=0n)return{A:r.A,F:f,qualified:false};let first=[fl(x*T,h),min(T,ce(y*T,l))],tail=[max(0n,l-y),max(0n,h-x)],gap=BigInt(res.P[1])-BigInt(res.E[0]);if(gap<=0n)throw Error('gap');return{A:r.A,F:f,first,tail,tailFrac:[T-first[1],T-first[0]],radialNorm:ce(3n*tail[1]*T,2n*gap),primary:first[0]>=700000000000n,positive:tail[0]>=10000000000n,tailPass:T-first[0]<=300000000000n}})}
return{err,un,F:a,Fu:u,Fc:cr,rows:rows(a),uniformRows:rows(u),crudeRows:rows(cr)}
}
return JSON.parse(JSON.stringify({Z,C,M,norm2,res:calc(prior.res),control:calc(prior.control)},(k,v)=>typeof v==='bigint'?String(v):v))
}return independent;