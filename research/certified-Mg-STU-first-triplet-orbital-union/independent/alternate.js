function audit(){
const S=10n**40n,U=4000n,fl=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),ce=(n,d)=>-fl(-n,d),min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;
function exp(n,d){if(n>=120n*d){if(8n**120n<=3n**120n*S)throw Error("tail");return[0n,1n]}let h=0;while(n*8n>d){d*=2n;h++}let lo=S,hi=S,t=1n,b=1n;for(let j=1;j<=50;j++){t*=n;b*=d*BigInt(j);let x=fl(t*S,b),y=ce(t*S,b);if(j%2){lo-=y;hi-=x}else{lo+=x;hi+=y}}lo-=ce(t*n*S,b*d*51n);while(h--){lo=fl(lo*lo,S);hi=ce(hi*hi,S)}return[lo,hi]}
let nodes=[0];while(nodes.at(-1)<160000){let x=nodes.at(-1);nodes.push(x+(x<16000?5:x<32000?10:x<64000?40:160))}let ex=nodes.map(x=>exp(1203n*BigInt(x)**2n,1000n*U*U)),reserve=x=>fl(max(-7n*U,7n*U-x)*S,49n*U),out=[];
for(let tang of [false,true])for(let e of [-245000,-241000]){let diag=Array.from({length:6200},()=>[0n,0n]),off=[],minK=null;
for(let i=0;i<6200;i++){let x=BigInt(nodes[i]),y=BigInt(nodes[i+1]),h=y-x,alpha=fl(S*(i?U:U-4n*h),2n*U),E=BigInt(e)*S/1000000n;
let err=ce(1816n*(4n*1203n*1203n*y*y+2n*1203n*1000n*U*U)*h*h*ex[i][1],1000n**3n*U**4n*8n);
let a=fl(-1816n*ex[i][1],1000n)-err+reserve(x)-E,b=fl(-1816n*ex[i+1][1],1000n)-err+reserve(y)-E;
if(i){a+=fl(-2n*U*S,x);b+=fl(-2n*U*S,y)}let ang=fl(3n*U*U*S,y*y);a+=tang?fl(3n*U*U*S*(y+2n*h),y*y*y):ang;b+=ang;let K=fl(9n*alpha*U*U,h*h)+min(a,b);if(K<=0n)throw Error("K");minK=minK===null?K:min(minK,K);
let M=[0n,0n,0n];for(let j=0;j<=4;j++){let t=BigInt(j),p=(4n-t)*a+t*b,q=4n*K*p-p*p,w=[7n,32n,12n,32n,7n][j];M[0]+=w*q*(4n-t)**2n;M[1]+=w*q*(4n-t)*t;M[2]+=w*q*t*t}
let d=256n*K*90n*U,entries=M.map((v,k)=>[fl(h*v,d)+fl((k===1?-1n:1n)*alpha*U,h),ce(h*v,d)+ce((k===1?-1n:1n)*alpha*U,h)]);
if(i){diag[i-1]=diag[i-1].map((v,j)=>v+entries[0][j]);off.push(entries[1])}diag[i]=diag[i].map((v,j)=>v+entries[2][j])}
let p=diag[0],least=p[0],n=0;for(let i=0;i<6200;i++){if(p[0]<=0n)throw Error("pivot "+i+" "+p);least=min(least,p[0]);n++;if(i===6199)break;let [a,b]=off[i],l=a<=0n&&b>=0n?0n:min(a*a,b*b),h=max(a*a,b*b);p=[diag[i+1][0]-ce(h,p[0]),diag[i+1][1]-fl(l,p[1])]}
out.push({affine:tang,e,ncheck:n,negative:0,least:String(least),minK:String(minK)})}return out}

if(typeof require==='function'&&require.main===module)console.log(JSON.stringify(audit(),null,2));
