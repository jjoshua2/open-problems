function moments(w,coeff0){
const edges=[];for(let y=0;y<6;y++)for(let x=0;x<6;x++)for(let [i,j]of [[6*y+x,6*y+(x+1)%6],[6*y+x,6*((y+1)%6)+x]]){let l=Math.min(i,j),h=Math.max(i,j),a=1n<<BigInt(l),b=1n<<BigInt(h);edges.push([a,b,a|b,b-2n*a])}
if(new Set(edges.map(e=>String(e[2]))).size!==72)throw Error("geometry");
const parity=x=>{let p=0;while(x){x&=x-1n;p^=1}return p},abs=x=>x<0n?-x:x,inc=(m,s,x)=>m.set(s,(m.get(s)||0n)+x),row=(s,cb)=>{let c=0;for(let [a,b,ab,between]of edges){let q=s&ab;if(q===ab)c++;else if(q)cb(s^ab,parity(s&between)?1n:-1n)}return c};
let prior=new Map(w.states.map((s,i)=>[BigInt(s),BigInt(w.coeff[i])])),tmp=new Map;for(let [s,v]of prior)row(s,(t,sign)=>{if(!prior.has(t))inc(tmp,t,-sign*v)});
let co=coeff0.map(BigInt),A=new Map([...prior].map(([s,v])=>[s,co[0]*v]));for(let [s,v]of tmp){if(!v)continue;let c=row(s,()=>{});if(c>6||840%(1+c))throw Error("charge");A.set(s,co[c+1]*BigInt(840/(1+c))*v)}tmp.clear();if(A.size!==117036)throw Error("base size");
let Hq=new Map,di=new Map,N=0n,actions=0;for(let [s,v]of A){N+=v*v;let c=row(s,(t,sign)=>{inc(Hq,t,sign*v);actions++});di.set(s,10*c);inc(Hq,s,10n*BigInt(c)*v);if(Hq.size>2000000)return {blocked:true,keys:Hq.size,processed:di.size,actions}}
let E=0n;for(let [s,v]of A)E+=v*(Hq.get(s)||0n);if(E*114620896535941992434535728285238584721005604529n!==-879999390772831650770940714953799443903493138730n*N)throw Error("prior exact");
let nz=0,heap=[],better=(a,b)=>a[1]>b[1]||a[1]===b[1]&&a[0]<b[0],worse=(a,b)=>better(b,a);
function siftUp(i){while(i>0){let p=(i-1)>>1;if(!worse(heap[i],heap[p]))break;[heap[i],heap[p]]=[heap[p],heap[i]];i=p}}
function siftDown(i){for(;;){let l=2*i+1,r=l+1,k=i;if(l<heap.length&&worse(heap[l],heap[k]))k=l;if(r<heap.length&&worse(heap[r],heap[k]))k=r;if(k===i)break;[heap[i],heap[k]]=[heap[k],heap[i]];i=k}}
for(let [s,v]of Hq){if(A.has(s)||!v)continue;nz++;let a=[s,abs(v)];if(heap.length<32768){heap.push(a);siftUp(heap.length-1)}else if(better(a,heap[0])){heap[0]=a;siftDown(0)}}
let shell=heap.map(x=>x[0]).sort((a,b)=>a<b?-1:a>b?1:0),boundary=heap[0],U=[...A.keys(),...shell],m=U.length,idx=new Map(U.map((s,i)=>[s,i])),rd=(a,b)=>{let s=a<0n?-1n:1n;return s*((2n*(s*a)+b)/(2n*b))},s=rd(E,N);
let qv=[],R=[],den=[],max=0n,mj=0n,md=1n;for(let w of U){let a=A.get(w)||0n,r=(Hq.get(w)||0n)-s*a,d=BigInt(di.get(w)??10*row(w,()=>{}))-s;if(d<=0n)throw Error("den");qv.push(a);R.push(r);den.push(d);if(abs(r)>max)max=abs(r);if(abs(r)*md>mj*d){mj=abs(r);md=d}}
let B=R.map(x=>rd(10n**9n*x,max)),C=R.map((x,i)=>rd(10n**9n*x*md,den[i]*mj));let hx=Hq.size;let G1=[N,0n,0n],G2=[N,0n,0n],H1=[E,0n,0n],H2=[E,0n,0n],J1=0n,J2=0n,links=0,outside=0;
for(let i=0;i<m;i++){let w=U[i],a=qv[i],b=B[i],c=C[i],h=Hq.get(w)||0n;G1[1]+=a*b;G1[2]+=b*b;G2[1]+=a*c;G2[2]+=c*c;H1[1]+=h*b;H2[1]+=h*c;let d=BigInt(row(w,(t,sign)=>{let j=idx.get(t);if(j===undefined){outside++;return}links++;H1[2]+=sign*b*B[j];H2[2]+=sign*c*C[j];J1+=sign*a*B[j];J2+=sign*a*C[j]}))*10n;H1[2]+=d*b*b;H2[2]+=d*c*c;J1+=d*a*b;J2+=d*a*c}
if(J1!==H1[1]||J2!==H2[1])throw Error("hermitian");
const str=x=>x.map(String);return {blocked:false,base:A.size,union:m,fullKeys:hx,outsideNonzero:nz,shell:shell.length,cut:[String(boundary[0]),String(boundary[1])],N:String(N),E:String(E),center:String(s),actions,links,outside,raw:{G:str(G1),H:str(H1),nz:B.filter(x=>x!==0n).length},jac:{G:str(G2),H:str(H2),nz:C.filter(x=>x!==0n).length},selected:shell.map(String)}}
