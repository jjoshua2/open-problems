function make(n,U,w,g,ss){
const masks=[];for(let m=0;m<1<<n;m++){let p=0;for(let z=m;z;z&=z-1)p++;if(p===n/2)masks.push(m)}
const M=masks.length,L=M*M, idx=new Map(masks.map((x,i)=>[x,i])), cs=g*g/w, c2=g*g/(2*w*w);
const states=[], edges=[], G=[], A=[], dim=[];
for(let i=0;i<M;i++)for(let j=0;j<M;j++){let a=masks[i],b=masks[j],d=0,del=[];for(let k=0;k<n;k++){let x=(a>>k&1)+(b>>k&1)-1;del.push(x);if(x===1)d++}let v=states.length;states.push({a,b,d,del});let r=ss.length===2&&d>0?Math.exp(-c2*(ss[0]-ss[1])**2*2*d):0;G.push(r);dim.push(ss.length===2&&d>0?2:1);
let h=(s,t)=>U*d+cs*(-n+2*d*(s*t-s-t));let h00=h(ss[0],ss[0]);if(dim[v]===2){let s=Math.sqrt(1-r*r),h01=h(ss[0],ss[1])*r,h11=h(ss[1],ss[1]);A.push([h00,(h01-r*h00)/s,(h11-2*r*h01+r*r*h00)/(s*s)])}else A.push([h00,0,0]);}
for(let v=0;v<L;v++){let {a,b,del}=states[v];for(let spin=0;spin<2;spin++){let mask=spin?b:a;for(let p=0;p<n-1;p++)if(((mask>>p)^(mask>>(p+1)))&1){let m=mask^(3<<p),u=spin?idx.get(a)*M+idx.get(m):idx.get(m)*M+idx.get(b);if(u<v)continue;let ds=states[u].del;let h=(i,j)=>-Math.exp(-c2*ds.reduce((acc,d,k)=>acc+(ss[i]*d-ss[j]*del[k])**2,0));let x=h(0,0),y=0,z=0,k=0;let rv=G[v],ru=G[u],sv=Math.sqrt(1-rv*rv),su=Math.sqrt(1-ru*ru);
if(dim[v]===2)y=(h(0,1)-rv*x)/sv;
if(dim[u]===2)z=(h(1,0)-ru*x)/su;
if(dim[v]===2&&dim[u]===2)k=(h(1,1)-ru*h(0,1)-rv*h(1,0)+ru*rv*x)/(su*sv);
edges.push([u,v,x,y,z,k]);}}}
function mv(v,out){for(let i=0;i<L;i++){let [a,b,c]=A[i];out[i*2]=a*v[i*2]+b*v[i*2+1];out[i*2+1]=b*v[i*2]+c*v[i*2+1]}for(let [u,vv,a,b,c,d] of edges){let i=2*u,j=2*vv;out[i]+=a*v[j]+b*v[j+1];out[i+1]+=c*v[j]+d*v[j+1];out[j]+=a*v[i]+c*v[i+1];out[j+1]+=b*v[i]+d*v[i+1]}}
let v=new Float64Array(2*L),out=new Float64Array(2*L);for(let i=0;i<L;i++)v[2*i]=1/Math.sqrt(L);let E,shift=4*n+2*n*cs+n*U;
for(let it=0;it<1600;it++){mv(v,out);let norm=0;E=0;for(let k=0;k<v.length;k++){E+=out[k]*v[k];out[k]=v[k]-out[k]/shift;norm+=out[k]*out[k]}norm=Math.sqrt(norm);for(let k=0;k<v.length;k++)out[k]/=norm;[v,out]=[out,v]}
let q=[];for(let i=0;i<L;i++){let r=G[i],s=Math.sqrt(1-r*r);q.push([Math.round(1e8*(v[2*i]-r*v[2*i+1]/s)),Math.round(1e8*v[2*i+1]/s)])}return {n,U,w,g,ss,E:E/n,q,states:states.length,edges:edges.length}
}