function peer(input,witness){
const abs=x=>x<0n?-x:x,gcd=(x,y)=>{x=abs(x);y=abs(y);while(y){[x,y]=[y,x%y]}return x},R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("den");if(b<0n){a=-a;b=-b}let d=gcd(a,b);return[a/d,b/d]},add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),sq=a=>mul(a,a),st=a=>a.map(String).join("/"),read=s=>R(...s.split("/")),Z=R(0),O=R(1);
let mon=(i,j,k,c=O)=>new Map([[i+","+j+","+k,c]]),sum=(...ps)=>{let out=new Map;for(let p of ps)for(let [k,v]of p){let u=add(out.get(k)??Z,v);if(u[0])out.set(k,u);else out.delete(k)}return out},prod=(...ps)=>{let out=mon(0,0,0);for(let p of ps){let r=new Map;for(let [a,x]of out)for(let [b,y]of p){let i=a.split(",").map(Number),j=b.split(",").map(Number),k=i.map((v,l)=>v+j[l]).join(","),v=add(r.get(k)??Z,mul(x,y));if(v[0])r.set(k,v);else r.delete(k)}out=r}return out},scale=(p,x)=>new Map([...p].map(([k,v])=>[k,mul(x,v)])),dx=(p,i,beta)=>{let d=new Map;for(let [k,v]of p){let x=k.split(",").map(Number),n=x[i];if(n){x[i]--;d.set(x.join(","),mul(v,R(n)))}}return i===0?sum(d,scale(p,neg(beta))):d};
const s=mon(1,0,0),t=mon(0,1,0),u=mon(0,0,1),one=mon(0,0,0),invu=mon(0,0,-1),D0=sum(prod(s,s),scale(prod(t,t),R(-1))),W=scale(prod(D0,u),R(1,4)),D2=scale(prod(u,u),R(1,3)),D4=scale(prod(u,u,u,u),R(1,5)),Wplus=scale(prod(u,sum(prod(s,s),scale(prod(u,u),R(-1)))),R(1,2)),Wminus=scale(prod(u,sum(prod(u,u),scale(prod(t,t),R(-1)))),R(1,2)),Vw=sum(scale(prod(s,u),R(-2)),scale(D0,R(1,4)));
const fac=[1n];for(let i=1;i<100;i++)fac.push(fac.at(-1)*BigInt(i));const beta=R(3,2),gamma=R(3),memo=new Map;
function int(p,b){let out=Z;for(let [key,c] of p){if(c[0]===0n)continue;let id=key+":"+st(b),v=memo.get(id);if(!v){let [i,j,k]=key.split(",").map(Number); // integrate t from0 to u, then u from0 to s
let m=R(1,j+1);k+=j+1;if(k<0)throw Error("u pole");m=div(m,R(k+1));i+=k+1;if(i<0)throw Error("s pole");v=mul(m,R(fac[i]*b[1]**BigInt(i+1),b[0]**BigInt(i+1)));memo.set(id,v)}out=add(out,mul(c,v))}return out}
const basis=[one,s,u,prod(s,s),prod(s,u),prod(u,u),prod(t,t),prod(s,s,s)],trial=new Map(input.trials[0].coefficients.map(([i,j,k,c])=>[[i,2*j,k].join(","),read(c)])),N=int(prod(W,trial,trial),R(5)),G=[],H=[],K=[],b=[];
for(let p of basis){let gr=[],hr=[],kr=[];b.push(int(prod(W,D2,p,trial),R(4)));for(let q of basis){gr.push(int(prod(W,D2,p,q),gamma));kr.push(int(prod(W,D4,p,q),gamma));
let d=[0,1,2].map(i=>dx(q,i,beta)),dd=[0,1,2].map(i=>dx(d[i],i,beta));
let WL=sum(scale(prod(W,sum(...dd)),two()),scale(prod(s,u,d[0]),R(2)),scale(prod(t,u,d[1]),R(-2)),prod(D0,d[2]),scale(prod(s,Wminus,invu,dx(d[0],2,beta)),R(2)),scale(prod(t,Wplus,invu,dx(d[1],2,beta)),R(2)));
let WX=scale(sum(prod(s,Wminus,d[0]),prod(t,Wplus,d[1]),scale(prod(W,u,d[2]),R(2))),R(1,3));
hr.push(int(sum(scale(prod(p,D2,WL),R(-1,2)),scale(prod(p,WX),R(-1)),prod(p,q,D2,Vw)),gamma));
}G.push(gr);H.push(hr);K.push(kr)}
function two(){return R(2)}
const L=R(-72593116857504900905025819n,25000000000000000000000000n),E=R(-10023011713786787238910874627172n,3451777965382951200969212793211n),delta=R(1277,1000000),Q=R(-5,2),pole=R(-2142770454757n,1000000000000n);
let err=div(mul(R(2),sub(E,L)),sub(Q,L));if(sub(sq(delta),err)[0]<=0n||sub(Q,E)[0]<=0n)throw Error("fidelity");
function dot(a,b){return a.reduce((z,v,i)=>add(z,mul(v,b[i])),Z)}function quad(a,mat){return dot(a,a.map((_,i)=>dot(a,mat[i])))}
const D=10n**50n,root=n=>{if(n<2n)return n;let k=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let r=(k+n/k)/2n;if(r>=k)return k;k=r}},sqrtUp=x=>{let num=x[0]*D*D,den=x[1],k=root(num/den);return R(k*k*den===num?k:k+1n,D)},A0=H.map((row,i)=>row.map((x,j)=>sub(x,mul(L,G[i][j]))));
let rows=[];for(let w of witness.rows){let q=w.q.map(read),o=sub(div(dot(q,b),sqrtUp(N)),mul(delta,sqrtUp(quad(q,K)))),den=quad(q,A0);if(o[0]<=0n||den[0]<=0n)throw Error("lower sign");let alpha=div(mul(R(2),sq(o)),den);rows.push({n:w.n,overlap:st(o),den:st(den),alpha:st(alpha)})}
let gap=sub(pole,E),upper=div(R(2),sq(gap)),generic=div(R(2),sq(sub(R(-2184606847426n,1000000000000n),E)));
return{N:st(N),G:G.map(r=>r.map(st)),H:H.map(r=>r.map(st)),K:K.map(r=>r.map(st)),b:b.map(st),fidelityErr:st(err),rows,gap:st(gap),upper:st(upper),generic:st(generic)}
}return peer;